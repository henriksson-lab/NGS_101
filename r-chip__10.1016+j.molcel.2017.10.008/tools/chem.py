from adapter_ligation import AdapterLigationGeometry
from dataclasses import replace
from copy import deepcopy
from types import SimpleNamespace
from chemdraw import Construct, Scene, complement_segments, feature, revcomp
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import Disposition, Terminal, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind
import illumina as il
from chemdraw import Segment
from protocol_model import role

def _part(name, base=None, n=None):
    return Segment(name, base*n, placeholder=True) if base is not None else role(name)

def _captured_state(label):
    sc=Scene()
    sc.strand("DNA", [role("R-loop-associated genomic DNA population")], label=label+" DNA")
    sc.strand("RNA", [role("independent hybrid-associated RNA population; pairing unassigned")], label=label+" RNA")
    return sc
# Chen et al., Nat. Protoc. 2019 (PMC6604627), Table 1 — transcribed as printed.
N9_HANDLE = "CAAGCAGAAGACGGCATACGAG"          # 5' tail of the /invddt/ N9 primer
OLIGO_A = "GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"  # 5'-/Phos/
OLIGO_B = "AGACGTGTGCTCTTCCGATCT"
PCR_PRIMER = "CAAGCAGAAGACGGCATACGAG"
BARCODE_PRIMER = "AATGATACGGCGACCACCGAGATCTACACNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT"
N9_PRIMER = N9_HANDLE + "N" * 9
# The barcode primer is P5, a 5-nt flexible barcode and the TruSeq Read 1 sequence.
assert BARCODE_PRIMER == il.P5 + "NNNNN" + il.TRUSEQ_READ1
SAMPLE_BARCODE = feature("rchip_barcode_primer_nnnnn", "sample_index", "unknown")


def _a_core() -> Segment:
    return Segment("oligo A paired core", OLIGO_A[:12])


def _a_tail() -> Segment:
    return Segment("oligo A 3-prime tail", OLIGO_A[12:])


def _copy_segments() -> list[Segment]:
    return [Segment("tailed-N9 handle", N9_HANDLE, "p7"),
            _part("N9 random-primer remnant", "N", 9),
            _part("R-loop DNA-derived insert")]


def _adapter_scene() -> Scene:
    sc = Scene()
    sc.strand("oligo A", [_a_core(), _a_tail()],
              label="5′-phosphorylated adapter oligo A", mod5="p")
    sc.anneal("oligo B", [Segment("B 5-prime tail", OLIGO_B[:8]),
                            Segment("B paired core", OLIGO_B[8:20]),
                            Segment("B 3-prime T overhang", OLIGO_B[20:])],
              to="oligo A", pair=("B paired core", "oligo A paired core"),
              label="adapter oligo B", unpaired=("B 5-prime tail",))
    sc.ligation_end("oligo B", "B 3-prime T overhang", kind="cohesive",
                    polarity="3-prime", owner="adapter", text="3′-T ligating end")
    return sc


def _one_end_tailed_scene(precursor: Scene) -> Scene:
    """Copied DNA: 5′ handle overhang at one end, a single 3′ dA at the other."""
    copy = precursor.strands["copy"]
    sc = Scene()
    sc.strand("copy", [*copy.segs, Segment("3-prime dA", "A")],
              label="tailed-N9 copy strand", mod5="/invddt/")
    template = precursor.strands["template"].segs
    sc.anneal("template", template, to="copy",
              pair=("R-loop DNA-derived insert'", "R-loop DNA-derived insert"),
              label="captured template DNA", unpaired=("R-loop DNA-derived insert'",))
    sc.overhang("copy", "3-prime dA", polarity="3-prime", owner="substrate", text="3′ dA")
    sc.note("copy", "5′ handle overhang blocks ligation at this end")
    return sc


def rchip_adapter_geometry(tailed: Scene, adapter: Scene) -> AdapterLigationGeometry:
    """Authors' 2019 R-ChIP protocol, Table 1 and steps 61–73: one-ended adapter geometry."""
    return AdapterLigationGeometry.known(
        "cohesive", tailed, adapter,
        contact_pairs=((adapter.overhangs[0], tailed.overhangs[0]),),
        statement="Table 1 of the authors’ 2019 protocol prints both adapter strands; "
                  "their 12-base antiparallel overlap leaves a 3′-T end compatible "
                  "with the single dA-tailed end of the copied DNA; the tailed-N9 "
                  "5′ overhang leaves the other end unligatable (Methods, 2017).")


def _ligated_scene(tailed: Scene, adapter: Scene) -> Scene:
    copy = tailed.strands["copy"]
    oligo_a = adapter.strands["oligo A"].segs
    oligo_b = adapter.strands["oligo B"].segs
    sc = Scene()
    sc.strand("copy", [*copy.segs, *oligo_a], label="ligated copy strand", mod5=copy.mod5)
    sc.anneal("template", tailed.strands["template"].segs, to="copy",
              pair=("R-loop DNA-derived insert'", "R-loop DNA-derived insert"),
              label="captured template DNA", unpaired=("R-loop DNA-derived insert'",))
    sc.anneal("oligo B", oligo_b, to="copy", pair=("B paired core", "oligo A paired core"),
              label="adapter oligo B", unpaired=("B 5-prime tail",))
    sc.junction("copy", copy.segs[-1].name, oligo_a[0].name, "adapter ligation")
    sc.note("template", "B 3′-T / template 5′ nick: sealing needs a 5′-phosphorylated template end (not stated)")
    return sc


def _rchip_library() -> Construct:
    return Construct([
        *_copy_segments(),
        Segment("dA-tail-derived A", "A"),
        Segment("adapter oligo A", OLIGO_A, "r1"),
        Segment("5-nt flexible barcode (barcode primer)", "N" * 5, "cbc",
                placeholder=True, feature=SAMPLE_BARCODE),
        Segment("P5 (barcode primer)", revcomp(il.P5), "p5"),
    ], name="strand-specific R-ChIP library")


def _oligo(name: str, seq: str) -> Construct:
    return Construct([Segment(name, seq)], name=name)


def _barcode_pcr_primer() -> Construct:
    return Construct([
        Segment("P5 tail", il.P5, "p5"),
        Segment("five-base barcode", "N" * 5, "cbc", placeholder=True, feature=SAMPLE_BARCODE),
        Segment("barcode-primer annealing arm", il.TRUSEQ_READ1, "r1"),
    ], name="barcode PCR primer")


def _copied_strand_scene(reference: Construct, *, mod5: str = "") -> Scene:
    scene = Scene()
    scene.strand("copy", [replace(segment, inferred=True) for segment in reference],
                 label=reference.name, mod5=mod5)
    return scene


def _founding_pcr_copies(graph, key, stock, pcr_primer, barcode, polymerase, final):
    """Trace the two founding copies within one source PCR tube, after denaturation."""
    copy = stock.state.strands["copy"]
    template = Construct(copy.segs, name="denatured, adapter-A-linked N9 copy")
    first = PrimerExtension(
        template, barcode.state, len(il.TRUSEQ_READ1), template_mod3=copy.mod3,
        statement="The Table 1 barcode primer pairs to oligo A. P5 and the flexible barcode remain free.")
    barcode_copy = first.product("barcode-primer-derived opposite strand")
    denatured = graph.product(
        key + "_denatured", template.name, MaterialKind.MOLECULAR,
        state=_copied_strand_scene(template, mod5=copy.mod5),
        chemical_state=template, inferred=True)
    heat = graph.input(key + "_heat", "Initial PCR denaturation", MaterialKind.CONDITION)
    graph.react(key + "_denature", "INFERRED within PCR — denature native ligation product",
                StepKind.THERMAL_TREATMENT, ((stock, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (denatured,))
    opposite = graph.product(
        key + "_opposite", barcode_copy.name, MaterialKind.MOLECULAR,
        state=_copied_strand_scene(barcode_copy), chemical_state=barcode_copy, inferred=True)
    graph.react(key + "_barcode_copy", "INFERRED within PCR — barcode primer copies the ligated strand",
                StepKind.EXTENSION, ((denatured, InputRole.TEMPLATE), (barcode, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)),
                (opposite,), geometry=first)
    second = PrimerExtension(
        barcode_copy, pcr_primer.state, len(PCR_PRIMER),
        statement="The short PCR primer binds the copied N9 handle on the barcode-primer strand.")
    completed = second.product("PCR-primer copy in the first representative duplex")
    if not PrimerExtension.matches_reference(completed, final):
        raise ValueError("R-ChIP PCR founding copies do not generate the reference library")
    duplex = Scene.duplex(
        [replace(segment, inferred=True) for segment in completed],
        label="representative R-ChIP cycling duplex",
        unpaired=tuple(segment.name + "'" for segment in completed if segment.is_role_token()))
    cycling = graph.product(
        key + "_duplex", "representative founding PCR duplex", MaterialKind.MOLECULAR,
        state=duplex, chemical_state=completed, inferred=True)
    graph.react(key + "_handle_copy", "INFERRED within PCR — short primer copies the opposite strand",
                StepKind.EXTENSION, ((opposite, InputRole.TEMPLATE), (pcr_primer, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)),
                (cycling,), geometry=second)
    geometry = PCRGeometry.exact(
        completed, PCRPrimer("PCR primer", PCR_PRIMER, len(PCR_PRIMER)),
        PCRPrimer("barcode primer", BARCODE_PRIMER, len(il.TRUSEQ_READ1)),
        statement="The Table 1 pair faces inward after the founding copies.")
    reviewed = tuple(key + suffix for suffix in ("_heat", "_denature", "_barcode_copy", "_handle_copy"))
    return cycling, geometry, reviewed


DEFINITION = SimpleNamespace(
    title="R-ChIP — in-vivo R-loop capture with inactive RNASEH1",
    doi="10.1016/j.molcel.2017.10.008", source="Chen et al., Molecular Cell (2017); explicitly selected 2019 reference protocol PMC6604627",
    summary="RNASEH1-bound genomic DNA is recovered by anti-V5 capture. A tailed N9 primer and one-ended adapter ligation preserve strand information.",
    caveat="The native graph selects the separately labelled 2019 reference implementation. The original2017 study and later2019 protocol differ in fragment/cycle selection; complete version equivalence is not inferred. The founding PCR copies are inferred from Table 1 and the covalently ligated strand. The captured template's 5′ phosphorylation remains unresolved. The5nt sample barcode is source-positive; its acquisition is unassigned.")

FINAL_LIBRARY = _rchip_library()
READ1 = replace(sp.TRUSEQ["R1"], note=(
    "2019 protocol, ‘Sequencing and basic data analysis’: “Sequence the R-ChIP library with Illumina read 1 sequencing "
    "primer on the HiSeq 2500”; the primer sequence itself is Illumina's."))
SEQ_PRIMERS = (READ1,)
READ_LENGTHS = {"Read 1": 40}
SPEC = SimpleNamespace(TITLE=DEFINITION.title, NOTES="01_r_chip.html",
    SOURCE='<a href="https://doi.org/10.1016/j.molcel.2017.10.008">Chen et al., Molecular Cell2017</a>; selected detailed reference: <a href="https://doi.org/10.1038/s41596-019-0154-6">Chen et al., Nature Protocols2019</a>.',
    SUMMARY=DEFINITION.summary, FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS,
    FINAL_CAPTION="Primer-derived R-ChIP endpoint; this completed duplex is not the incoming partially duplex ligation product.",
    SEQUENCING_INTRO="The2019 reference reports single-end40nt Read1 on HiSeq2500. Index acquisition is unassigned; source barcode presence is not a demonstrated index read.",
    SHOW_READ_CONTENT=False,
    READ_SPECS=(sp.read_spec("Read 1",40,"captured DNA signal from ligated adapter side","include"),sp.read_spec("Index 1 (i7)","unassigned","Acquisition unassigned","undetermined"),sp.read_spec("Index 2 (i5)","unassigned","Source5nt barcode near P5; physical acquisition unassigned","undetermined")))
SPEC.CAVEAT = DEFINITION.caveat
SPEC.READ_LENGTHS = READ_LENGTHS
SPEC.oligos = lambda: (
    f"<b>Tailed N9 primer</b> — 5′-/invddt/{N9_PRIMER}-3′",
    f"<b>Adapter oligo A</b> — 5′-/Phos/{OLIGO_A}-3′",
    f"<b>Adapter oligo B</b> — 5′-{OLIGO_B}-3′",
    f"<b>PCR primer</b> — 5′-{PCR_PRIMER}-3′",
    f"<b>Barcoded PCR primer</b> — 5′-{BARCODE_PRIMER}-3′ (NNNNN: flexible barcode)",
)


def adapter_geometry():
    return protocol_graph().steps["adapter_ligation"].geometry


def _cleanup(graph,key,template,reagent):
    selection=graph.input(key+'_selection',reagent,MaterialKind.SELECTION)
    kept=graph.product(key+'_retained','recovered '+template.label,MaterialKind.MOLECULAR,state=template.state)
    waste=graph.product(key+'_waste','removed purification supernatant/washes',MaterialKind.WASTE)
    graph.react(key,'Recover source DNA fraction',StepKind.CLEANUP,((template,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
    graph.discard(waste,'Physically removed by source column or precipitation transfer; not a claim that all individual off-products are removed.')
    return kept


def _hybrid_graph(definition, final: Construct) -> ProtocolGraph:
    """Typed graph: 2017 Methods (“Strand-specific R-ChIP Library Construction”) with
    reagents and conditions from the authors' 2019 protocol (PMC6604627, Steps 61–74 onward and its sequencing section)."""
    source = definition.source + '; selected2019reference doi:10.1038/s41596-019-0154-6'
    graph = ProtocolGraph(definition.title, authority=source)
    chromatin = graph.input('rloop_chromatin', 'chromatin containing R-loops', MaterialKind.BIOLOGICAL, state=_captured_state("RNASEH1-associated chromatin"), primary=True)
    formaldehyde = graph.input('formaldehyde', '2019reference:1%formaldehyde,10minRT; glycine quench', MaterialKind.CONDITION)
    fixed = graph.product('fixed_chromatin', 'cross-linked R-loop chromatin', MaterialKind.MOLECULAR, state=_captured_state("RNASEH1-associated chromatin"))
    graph.react('crosslink', 'Cross-link cells', StepKind.CROSS_LINKING, ((chromatin, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)), (fixed,))
    sonication = graph.input('sonication', '2019reference nuclear lysis and sonication;100–600bp test range', MaterialKind.CONDITION)
    sheared = graph.product('sheared_chromatin', 'sheared fixed chromatin', MaterialKind.MOLECULAR, state=_captured_state("RNASEH1-associated chromatin"))
    graph.react('shear', 'Shear cross-linked chromatin', StepKind.FRAGMENTATION, ((fixed, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)), (sheared,))
    v5_antibody = graph.input('v5_antibody', 'anti-V5 antibody magnetic beads (overnight, 4 °C)', MaterialKind.SELECTION)
    inactive_rnaseh = graph.input('inactive_rnaseh1', 'V5–RNASEH1 D210N R-loop binder', MaterialKind.SELECTION)
    captured = graph.product('captured_rloop_dna', 'captured R-loop chromatin', MaterialKind.MOLECULAR, state=_captured_state("captured R-loop-associated material"))
    rejected = graph.product('uncaptured_chromatin', 'uncaptured chromatin (washed off with TSE I–III, TE)', MaterialKind.WASTE)
    graph.react('immunoprecipitate', 'Immunoprecipitate V5–RNASEH1-bound R-loops', StepKind.AFFINITY_CAPTURE, ((sheared, InputRole.TEMPLATE), (inactive_rnaseh, InputRole.SELECTION), (v5_antibody, InputRole.SELECTION)), (captured, rejected))
    graph.discard(rejected, 'not retained by anti-V5 immunoprecipitation; washed away')
    reverse = graph.input('decrosslink_condition', 'SDS elution; overnight 65 °C de-cross-linking', MaterialKind.CONDITION)
    rnase_pk = graph.input('rnase_a_proteinase_k', 'RNase A then proteinase K', MaterialKind.CATALYST)
    purified_state=Scene();purified_state.strand('DNA',[role('recovered R-loop DNA component')],label='DNA recovered for library construction')
    purified_state.strand('residualRNA',[role('residual RNA recovery unassigned')],label='RNA digestion/extraction is not a claim of complete RNA removal')
    purified = graph.product('purified_hybrid_dna', 'purified captured DNA reaction material', MaterialKind.MOLECULAR, state=purified_state)
    digested = graph.product('protein_rna_digest', 'digested protein and RNase A-sensitive RNA, extracted', MaterialKind.WASTE)
    graph.react('decrosslink_purify', 'Elute, de-cross-link, digest and phenol-extract', StepKind.DEPROTEINIZATION, ((captured, InputRole.TEMPLATE), (reverse, InputRole.CONDITION), (rnase_pk, InputRole.CATALYST)), (purified, digested))
    graph.discard(digested, 'removed by phenol and phenol:chloroform:isoamyl alcohol extraction and ethanol precipitation')
    reviewed = ['rloop_chromatin', 'formaldehyde', 'crosslink', 'sonication', 'shear', 'v5_antibody', 'inactive_rnaseh1', 'immunoprecipitate', 'decrosslink_condition', 'rnase_a_proteinase_k', 'decrosslink_purify']
    denaturing = graph.input('denaturing_condition', '95 °C 5 min with N9 primer, then 25 °C 5 min', MaterialKind.CONDITION)
    single = graph.product('single_stranded_captured_dna', 'single-stranded captured DNA with N9 primer; binding register unassigned', MaterialKind.MOLECULAR, state=deepcopy(purified_state))
    single.state.strand('N9 primer',[Segment('N9 handle',N9_HANDLE),Segment('N9 random','N'*9,placeholder=True)],label='N9 reagent; native annealing register unassigned',mod5='/invddt/')
    n9_state=Scene();n9_state.strand('tailed N9',[Segment('N9 handle',N9_HANDLE),Segment('N9 random','N'*9,placeholder=True)],label='source tailed N9; inverted5′ddT end chemistry declared',mod5='/invddt/')
    n9 = graph.input('tailed_n9_primer', 'tailed N9 random primer (5′-/invddt/)', MaterialKind.OLIGO, state=n9_state)
    graph.react('denature', 'Denature captured DNA and anneal the tailed N9 primer', StepKind.HYBRIDIZATION, ((purified, InputRole.TEMPLATE), (n9, InputRole.STRUCTURAL), (denaturing, InputRole.CONDITION)), (single,))
    polymerase = graph.input('copy_polymerase', 'phi29 DNA polymerase (30 °C 20 min; 65 °C 10 min)', MaterialKind.CATALYST)
    primed_scene = Scene()
    primed_scene.strand('copy', _copy_segments(), label='tailed-N9 copy strand', mod5='/invddt/')
    primed_scene.anneal('template', complement_segments(_copy_segments()[1:]), to='copy', pair=("R-loop DNA-derived insert'", 'R-loop DNA-derived insert'), label='captured template DNA', unpaired=("R-loop DNA-derived insert'",))
    primed = graph.product('n9_copied_dna', 'tailed-N9 copied dsDNA', MaterialKind.MOLECULAR, state=primed_scene)
    graph.react('random_primer_copy', 'Extend the tailed N9 primer on the captured DNA', StepKind.EXTENSION, ((single, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST)), (primed,))
    primed = _cleanup(graph, 'extension_cleanup', primed, 'PureLinkPCRMicroKit;20µl eluate (Step64)')
    tailing = graph.input('a_tailing_enzyme', 'Klenow fragment (3′→5′ exo−), dATP, 37 °C 30 min', MaterialKind.CATALYST)
    tailed = graph.product('one_end_da_tailed', 'one-end dA-tailed copied DNA', MaterialKind.MOLECULAR, state=_one_end_tailed_scene(primed.state))
    graph.react('da_tail', 'Add one 3-prime dA to the unobstructed end', StepKind.TAILING, ((primed, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (tailed,))
    tailed = _cleanup(graph, 'tailing_cleanup', tailed, 'PureLinkPCRMicroKit;13µl eluate (Step67)')
    adapter = graph.input('illumina_adapter', 'annealed oligo A/B adapter (Table 1)', MaterialKind.ADAPTER, state=_adapter_scene())
    ligase = graph.input('dna_ligase', 'T4 DNA ligase, 2 h RT', MaterialKind.CATALYST)
    tagged = graph.product('one_end_ligated_dna', 'one-end-adapter-ligated DNA', MaterialKind.MOLECULAR, state=_ligated_scene(tailed.state, adapter.state))
    graph.react('adapter_ligation', 'Ligate the adapter to the dA-tailed end only', StepKind.LIGATION, ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (tagged,), geometry=rchip_adapter_geometry(tailed.state, adapter.state))
    reviewed.extend(('denaturing_condition', 'denature', 'tailed_n9_primer', 'copy_polymerase', 'random_primer_copy', 'a_tailing_enzyme', 'da_tail', 'illumina_adapter', 'dna_ligase', 'adapter_ligation'))
    forward = graph.input('library_forward_primer', 'PCR primer (Table 1)', MaterialKind.OLIGO, state=_oligo('PCR primer', PCR_PRIMER))
    reverse_p = graph.input('library_reverse_primer', 'barcode primer (Table 1)', MaterialKind.OLIGO, state=_barcode_pcr_primer())
    pcr_polymerase = graph.input('pcr_polymerase', 'Phusion High-Fidelity DNA polymerase', MaterialKind.CATALYST)
    stock = graph.product('ligation_stock','remaining native ligation stock for finalPCR',MaterialKind.MOLECULAR,state=tagged.state)
    trial_inputs = tuple(
        graph.product(f'ligation_test_{count}', f'Ligation aliquot for the {count}-cycle test',
                      MaterialKind.MOLECULAR, state=tagged.state)
        for count in (14, 16))
    graph.react('pcr_aliquots', 'Take two test aliquots and retain the production stock',
                StepKind.SPLIT, ((tagged, InputRole.TEMPLATE),), (stock, *trial_inputs),
                changes_molecule=False)
    test_products = []
    for count, aliquot in zip((14, 16), trial_inputs, strict=True):
        key = f'test_{count}'
        test, test_geometry, test_steps = _founding_pcr_copies(
            graph, key, aliquot, forward, reverse_p, pcr_polymerase, final)
        reviewed.extend(test_steps)
        tested = graph.product(key + '_products', f'{count}-cycle test PCR products',
                               MaterialKind.MOLECULAR, state=final)
        graph.react(key + '_pcr', f'Amplify the independent {count}-cycle test aliquot',
                    StepKind.PCR, ((test, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                   (reverse_p, InputRole.STRUCTURAL),
                                   (pcr_polymerase, InputRole.CATALYST)),
                    (tested,), geometry=test_geometry)
        reviewed.append(key + '_pcr')
        test_products.append(tested)
    gel_check = graph.product('test_gel_assessment', 'Separate test products resolved on 2% agarose',
                              MaterialKind.QC)
    chosen = graph.product('production_cycles', 'Production cycle count selected by the test gel',
                           MaterialKind.CONDITION)
    graph.react('assess_trial_pcr', 'Compare both test reactions on agarose and select production cycles',
                StepKind.GENERIC, tuple((product, InputRole.TEMPLATE) for product in test_products),
                (gel_check, chosen), changes_molecule=False)
    graph.mark_terminal(Terminal(gel_check.id, Disposition.QC, 'Analytical gel comparison.'))
    reviewed.extend(('assess_trial_pcr', 'production_cycles'))
    stock, library_geometry, library_steps = _founding_pcr_copies(graph, 'production', stock, forward, reverse_p, pcr_polymerase, final)
    reviewed.extend(library_steps)
    amplified = graph.product('amplified_library', 'amplified R-ChIP library', MaterialKind.MOLECULAR, state=final)
    graph.react('library_pcr', '2019 reference: amplify the retained library at the gel-selected cycle count', StepKind.PCR, ((stock, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse_p, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST), (chosen, InputRole.CONDITION)), (amplified,),
                geometry=library_geometry)
    amplified = _cleanup(graph,'pcr_precipitation',amplified,'glycogen/sodiumacetate/ethanol;−80°C30min;centrifuge/recoverpellet, dissolve20µlloadingbuffer')
    gel = graph.input('gel_isolation', '2019reference2%agarose;140–350bp excision;PureLinkQuickGelExtraction15µlwater', MaterialKind.SELECTION)
    library = graph.product('sequencing_library', definition.title + ' sequencing library', MaterialKind.LIBRARY, state=final)
    off_size = graph.product('off_size_products', 'products outside the excised size range', MaterialKind.WASTE)
    graph.react('size_select', 'Gel-isolate the library size range', StepKind.SELECTION, ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (library, off_size))
    graph.discard(off_size, 'left in the agarose gel')
    graph.sequence(library, SequencingPlan(library=final, primers=SEQ_PRIMERS, acquired_roles=('Read 1',), read_lengths=READ_LENGTHS, read_uses={'Read 1': 'include'}))
    graph.annotate(SourceDiscrepancy(
        'size_select', 'Excised library size range',
        (SourceClaim('Chen et al. 2017 Mol Cell, STAR Methods “Strand-specific R-ChIP Library Construction”', '16–18 PCR cycles; products of 130–350 bp gel-isolated'),
         SourceClaim('Chen et al. 2019 Nat Protoc (PMC6604627), PCR and library recovery steps', 'test PCR at 14 and 16 cycles (18 if weak); gel slice of 140–350 bp excised')),
        'Graph selects the2019 reference: test14/16cycles,18ifweak; final140–350bp gel selection. Original2017 values remain a separate source version.',
        'The later detailed reference implementation is not proof of exact original2017 execution; source versions are kept distinct.',
        'Which range applied to a given deposited dataset is not resolved by these passages.'))
    reviewed.extend(('library_forward_primer', 'library_reverse_primer', 'pcr_polymerase', 'library_pcr', 'amplified_library', 'gel_isolation', 'size_select', 'sequencing_library'))
    reviewed.extend(('extension_cleanup_selection','extension_cleanup','tailing_cleanup_selection','tailing_cleanup','pcr_aliquots','pcr_precipitation_selection','pcr_precipitation'))
    graph.annotate(Highlight('pcr_precipitation','Printed centrifugation temperature remains unresolved','The2019 PCR recovery passage prints16000g15min at80°C after−80°C precipitation. No corrected centrifugation temperature is assigned here; this graph records pellet recovery only.'))
    graph.declare_reviewed_scope(tuple(reviewed), source)
    return graph.require_publishable()


def protocol_graph():
    d = DEFINITION
    final = SPEC.FINAL_LIBRARY
    primers = SPEC.SEQ_PRIMERS
    return _hybrid_graph(d, final)
SPEC.protocol_graph = protocol_graph
