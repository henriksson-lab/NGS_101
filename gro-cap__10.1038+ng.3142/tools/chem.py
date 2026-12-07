from dataclasses import dataclass
from types import SimpleNamespace

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from illumina import TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
import seqprimers as sp
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (AnnotationSlot, DetailView, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role
from protocol_model import molecule as drawn_molecule

@dataclass(frozen=True)
class Definition:
    title: str
    doi: str
    citation: str
    summary: str
    endpoint: str
    notes: str
    caveat: str = ""


def make_spec(d: Definition, final: Construct, *, unavailable: str,
              oligos=lambda: ()):
    """Assemble page fields from choices declared by the owning protocol."""
    return SimpleNamespace(
        TITLE=d.title, NOTES=d.notes,
        SOURCE=f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a>.',
        SUMMARY=d.summary, CAVEAT=d.caveat, FINAL_LIBRARY=final, SEQ_PRIMERS=(),
        FINAL_CAPTION=d.endpoint, SEQUENCING_INTRO=d.endpoint, READ_LENGTHS=None,
        SEQUENCING_ENDING=d.endpoint, SEQUENCING_UNAVAILABLE=unavailable,
        oligos=oligos)


KRUESI = 'Kruesi et al., eLife 2013, doi:10.7554/eLife.00808, Methods pp. 22–23'
ILLUMINA = 'Illumina TruSeq Small RNA adapter sequences, document 1000000002694 v22'
RA3 = TRUSEQ_SMALL_RNA_RA3
RA5 = TRUSEQ_SMALL_RNA_RA5
RP1_REFERENCE = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
RT_PROGRAM = ((44, 15), (52, 45))  # Core 2008 original SOM p. 19
PCR_CYCLES = 15
PAGE_MIN_NT = 90  # strictly greater than this threshold
DEFINITION = Definition("GRO-cap — capped global run-on sequencing", "10.1038/ng.3142", "Core et al., Nature Genetics (2014)", "BrUTP-labelled global run-on RNA is subjected to enzymatic cap selection, enriching the capped 5′ ends of nascent promoter and enhancer transcripts.", "The informative base is the first transcribed nucleotide immediately downstream of the ligated 5′ adapter.", "01_gro_cap.html", "Kruesi et al. (2013), explicitly followed by Core et al. (2014), ligate RA3 before cap selection and RA5 afterward. Unlike Kruesi's GRO-seq, the GRO-cap run-on RNA is not base-hydrolysed before the first anti-BrU bead enrichment. The published no-TAP aliquot measures background; this schematic follows the TAP+ library. Illumina's 2011 guide corroborates Kruesi's RA3 and RA5 part numbers, while its current sequence table prints their bases. Kruesi also prints the RA3 read-through trimming target; this is not a full modified ordering strand. Exact historical reagent-sequence continuity and the 2014 GRO-cap primer/index assignment remain unverified. A separate local panel shows a compatible RP1 footprint from the adjacent GRO-seq method.")

# The GRO-seq paragraph next to GRO-cap prints an RPI six-base-index family.
# That adjacent method does not assign a primer/index to the GRO-cap library.
FINAL_LIBRARY = Construct([
    role("unassembled library left end"), role("GRO-cap assay-derived cDNA"),
    role("unassembled library right end"),
], name=DEFINITION.title + " unresolved physical endpoint")
globals().update(vars(make_spec(DEFINITION, FINAL_LIBRARY,
    unavailable='The historical GRO-cap primer pair, indexing assignment and completed molecular endpoint are not assembled. The adjacent GRO-seq RPI family does not establish a GRO-cap index or its length. Core et al. 2008 identifies the inherited RT, RNA digestion, PCR and PAGE operations.',
    oligos=lambda: (
        f'<b>RA3, named by Kruesi; current Illumina kit reference</b> — 5′-<inf>{RA3}</inf>-3′ (RNA 3′ adapter; vendor uses T spelling)',
        f'<b>RA5, named by Kruesi; current Illumina kit reference</b> — 5′-<inf>{RA5.replace("T", "U")}</inf>-3′ (vendor RNA spelling; model uses T for construct arithmetic)',
    ))))
SUMMARY = ("The single-end cDNA read reports the nascent RNA start. Analysis trims "
           "it to 30 bases before alignment; acquired cycles and index reads remain "
           "unassigned. The opening RNA already carries RA3 and the BrU label from "
           "the preceding run-on and first ligation, shown in the full preparation. "
           "Cap selection and RA5 ligation remain in the open workflow.")
ACQUIRED_ROLES=("Read 1",)
READ_SPECS=(sp.read_spec("Read 1", "acquired cycles unassigned",
    "Deposited GRO-cap experiments declare single-end HiSeq 2000 acquisition; mapped reads are trimmed to 30 bases.",
    "include"),)
SEQUENCING_ENDING="GEO-linked SRA experiments SRX682016–SRX682019 declare single-end Illumina HiSeq 2000 acquisition. Read 1 was trimmed to 30 bases before alignment. TSS prediction uses mapped GRO-cap data summarized in fixed 10-base intervals. Acquired cycle count remains unassigned."


def _ligate_named_adapter(graph, prefix, template, position, sequence, reviewed):
    """Keep source-named adapter identity and ligating end beside this protocol."""
    label = f'TruSeq RNA {position} adapter ({prefix.upper()})'
    donor = Segment(prefix.upper(), sequence, inferred=True)
    donor_end = '5-prime' if position == '3-prime' else '3-prime'
    donor_scene = Scene()
    donor_scene.strand('adapter', [donor], label=label)
    donor_scene.ligation_end('adapter', donor.name, kind='single-strand',
                              polarity=donor_end, owner='adapter')
    adapter = graph.input(prefix + '_adapter', label, MaterialKind.ADAPTER, state=donor_scene)
    ligase = graph.input(prefix + '_ligase', 'T4 RNA ligase I', MaterialKind.CATALYST)
    precursor = template.state.strands['molecule']
    if position == '3-prime':
        parts = (*precursor.segs, donor)
        junctions = ((precursor.segs[-1].name, donor.name, 'ligation'),)
    else:
        parts = (donor, *precursor.segs)
        junctions = ((donor.name, precursor.segs[0].name, 'ligation'),
                     (precursor.segs[-2].name, precursor.segs[-1].name, 'prior ligation'))
    product = graph.product(prefix + '_product', label + '-ligated RNA',
                            MaterialKind.MOLECULAR,
                            state=drawn_molecule(label + '-ligated RNA', parts,
                                                 junctions=junctions))
    geometry = AdapterLigationGeometry.known(
        'single-strand', template.state, adapter.state,
        statement=f'{KRUESI} names {label} and its ligation position. Illumina Rev C (2011) '
                  f'corroborates the component part number and {ILLUMINA} prints this sequence. '
                  'Exact 2013 reagent-sequence continuity is unverified.')
    graph.react(prefix + '_ligation', 'INFERRED — ligate ' + label + ' using current kit-reference bases',
                StepKind.LIGATION,
                ((template, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (product,),
                geometry=geometry, source=KRUESI)
    reviewed.extend((prefix + '_adapter', prefix + '_ligase', prefix + '_ligation'))
    return product

def first_strand_parts():
    return (
        role("historical RT-primer-derived region", inferred=True),
        role("nascent RNA cDNA"),
        Segment("copied RA5", revcomp(RA5), inferred=True),
    )


def forward_reference_anneal(retained_strand):
    """Check the adjacent assay's RP1 against the retained cDNA reference."""
    anneal_nt = len(RP1_REFERENCE) - len("AATGATACGGCGACCACCGAGATCTACAC")
    primer = Construct([
        Segment("RP1 free 5′ tail", RP1_REFERENCE[:-anneal_nt], inferred=True),
        Segment("RP1 3′ arm", RP1_REFERENCE[-anneal_nt:], inferred=True),
    ], name="INFERRED — compatible RP1 reference")
    return PrimerExtension(
        Construct(retained_strand.segs, name=retained_strand.label),
        primer, anneal_nt,
        "RP1 from the adjacent GRO-seq library pairs to the copied RA5 arm.",
        template_mod3=retained_strand.mod3,
    )


def _runon_cap_graph(d: Definition, final: Construct) -> ProtocolGraph:
    source = f'{d.citation}; doi:{d.doi}'
    graph = ProtocolGraph(d.title, authority=source)
    nuclei = graph.input('nuclei', 'isolated nuclei containing engaged RNA polymerases', MaterialKind.BIOLOGICAL, state=molecule('isolated nuclei', (role('engaged RNA polymerase'), role('nascent RNA'))), primary=True)
    label_name = 'BrUTP'
    # Kruesi 2013 Methods p.21 'NRO reaction': 500 uM ATP/GTP/Br-UTP, 2 uM CTP (+32P-CTP),
    # 1% sarkosyl, 5 min at 30 C; GRO-cap RNA is then NOT base-hydrolysed (p.22).
    label = graph.input('labelled_ntp', 'Br-UTP with ATP, GTP and limiting CTP (1% sarkosyl run-on, 5 min, 30 °C)', MaterialKind.MOLECULAR, source=KRUESI)
    polymerase = graph.input('engaged_polymerase', 'engaged endogenous RNA polymerase', MaterialKind.CATALYST)
    capped = role('capped nascent 5-prime end')
    body = role('nascent RNA body')
    runon_state = molecule('labelled run-on RNA', (capped, body))
    runon_state.strands['molecule'].mod3 = 'OH'
    runon_state.ligation_end('molecule', body.name, kind='single-strand',
                             polarity='3-prime', owner='substrate')
    runon = graph.product('runon_rna', 'affinity-labelled nuclear run-on RNA',
                          MaterialKind.MOLECULAR, state=runon_state)
    graph.react('run_on', 'Extend engaged polymerases with ' + label_name, StepKind.RUN_ON, ((nuclei, InputRole.TEMPLATE), (label, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (runon,))
    capture_label = 'anti-deoxyBrU agarose beads (Santa Cruz sc-32323-ac)'  # Kruesi p.21 'Bead pre-wash'
    capture = graph.input('runon_capture', capture_label, MaterialKind.SELECTION)
    enriched = graph.product('enriched_runon', 'affinity-enriched run-on RNA', MaterialKind.MOLECULAR, state=runon.state)
    unlabelled = graph.product('unlabelled_rna', 'RNA not extended in the run-on', MaterialKind.WASTE)
    graph.react('enrich_runon', 'Affinity-enrich full-length (not base-hydrolysed) run-on RNA', StepKind.AFFINITY_CAPTURE, ((runon, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched, unlabelled))
    graph.discard(unlabelled, 'did not acquire the run-on affinity label')
    reviewed = ['nuclei', 'labelled_ntp', 'engaged_polymerase', 'run_on', 'runon_capture', 'enrich_runon']
    ligated3 = _ligate_named_adapter(graph, 'ra3', enriched, '3-prime', RA3, reviewed)
    capture2 = graph.input('second_capture', 'second anti-BrdU affinity capture', MaterialKind.SELECTION)
    enriched2 = graph.product('twice_enriched_rna', 'RA3-ligated run-on RNA after second BrU capture', MaterialKind.MOLECULAR, state=ligated3.state)
    rejected2 = graph.product('second_capture_reject', 'RNA not retained by second BrU capture', MaterialKind.WASTE)
    graph.react('enrich_after_ra3', 'Affinity-enrich RA3-ligated run-on RNA', StepKind.AFFINITY_CAPTURE,
                ((ligated3, InputRole.TEMPLATE), (capture2, InputRole.SELECTION)),
                (enriched2, rejected2), source=KRUESI, changes_molecule=False)
    graph.discard(rejected2, 'not recovered by the second BrU affinity capture')
    terminator = graph.input('terminator', 'Terminator 5-prime phosphate-dependent exonuclease', MaterialKind.CATALYST)
    terminator_selected = graph.product('terminator_selected', 'capped RNA retained after 5-prime-monophosphate digestion', MaterialKind.MOLECULAR, state=enriched2.state)
    degraded_uncapped = graph.product('degraded_uncapped', 'uncapped monophosphate RNA degraded by Terminator', MaterialKind.WASTE)
    graph.react('terminator_digest', 'Degrade uncapped 5-prime-monophosphate RNA', StepKind.DIGESTION,
                ((enriched2, InputRole.TEMPLATE), (terminator, InputRole.CATALYST)),
                (terminator_selected, degraded_uncapped), source=KRUESI)
    graph.discard(degraded_uncapped, 'Terminator exonuclease removes uncapped 5-prime-monophosphate RNA')
    phosphatase = graph.input('phosphatase', 'Antarctic phosphatase', MaterialKind.CATALYST)
    dephosphorylated = graph.product('dephosphorylated_rna', 'RNA after residual uncapped-end dephosphorylation', MaterialKind.MOLECULAR, state=terminator_selected.state)
    graph.react('dephosphorylate', 'Dephosphorylate residual uncapped 5-prime ends', StepKind.DEPHOSPHORYLATION, ((terminator_selected, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,), source=KRUESI)
    tap = graph.input('tap', 'tobacco acid pyrophosphatase', MaterialKind.CATALYST)
    body, ra3 = dephosphorylated.state.strands['molecule'].segs[-2:]
    decapped = drawn_molecule('GRO-cap cap-selected RNA', (body, ra3),
                              junctions=((body.name, ra3.name, 'ligation'),))
    decapped.strands['molecule'].mod5 = 'P'
    decapped.ligation_end('molecule', body.name, kind='single-strand',
                          polarity='5-prime', owner='substrate')
    cap_selected = graph.product('cap_selected_rna',
                                 'decapped nascent RNA with ligatable 5-prime monophosphate',
                                 MaterialKind.MOLECULAR, state=decapped)
    graph.react('decap', 'Decap protected RNA ends with TAP', StepKind.CHEMICAL_CONVERSION, ((dephosphorylated, InputRole.TEMPLATE), (tap, InputRole.CATALYST)), (cap_selected,))
    reviewed.extend(('second_capture', 'enrich_after_ra3', 'terminator',
                     'terminator_digest', 'phosphatase', 'dephosphorylate',
                     'tap', 'decap'))
    ligated5 = _ligate_named_adapter(graph, 'ra5', cap_selected, '5-prime', RA5, reviewed)
    capture3 = graph.input('third_capture', 'third anti-BrdU affinity capture', MaterialKind.SELECTION)
    enriched3 = graph.product('fully_ligated_enriched', 'RA5/RA3-ligated RNA after third BrU capture', MaterialKind.MOLECULAR, state=ligated5.state)
    rejected3 = graph.product('third_capture_reject', 'RNA not retained by third BrU capture', MaterialKind.WASTE)
    graph.react('enrich_after_ra5', 'Affinity-enrich RA5/RA3-ligated run-on RNA', StepKind.AFFINITY_CAPTURE,
                ((ligated5, InputRole.TEMPLATE), (capture3, InputRole.SELECTION)),
                (enriched3, rejected3), source=KRUESI, changes_molecule=False)
    graph.discard(rejected3, 'not recovered by the third BrU affinity capture')
    reviewed.extend(('third_capture', 'enrich_after_ra5'))
    completion_source = 'Core et al. 2008 original Science SOM pp. 18–19, inherited explicitly by Kruesi GRO-cap'
    rt_primer = graph.input('library_rt_primer', 'Illumina Small RNA kit RT primer; historical strand unassigned', MaterialKind.OLIGO, source=completion_source)
    rt_enzyme = graph.input('library_reverse_transcriptase', 'SuperScript III', MaterialKind.CATALYST, source=completion_source)
    hybrid_view = Scene()
    hybrid_view.strand("RNA template", list(enriched3.state.strands["molecule"].segs),
                       label="adapter-ligated RNA template")
    hybrid_view.strand("first-strand cDNA", list(first_strand_parts()),
                       label="INFERRED — regional cDNA path")
    hybrid = graph.product('library_cdna', 'reverse-transcribed RNA/cDNA material', MaterialKind.MOLECULAR,
                           state=hybrid_view, inferred=True)
    programme = ', then '.join(f'{temperature}°C for {minutes} min' for temperature, minutes in RT_PROGRAM)
    graph.react('library_rt', 'Reverse-transcribe with the inherited kit primer: ' + programme, StepKind.REVERSE_TRANSCRIPTION,
                ((enriched3, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt_enzyme, InputRole.CATALYST)),
                (hybrid,), source=completion_source)
    rnases = graph.input('library_rnases', 'RNase cocktail and RNase H', MaterialKind.CATALYST, source=completion_source)
    pcr_preparation = molecule('INFERRED — selected cDNA after RNA digestion', first_strand_parts())
    pcr_preparation.strand('RNA digest', [role('possible co-carried RNA digestion products')],
                           label='RNA digestion products. Physical separation is unassigned.')
    cdna = graph.product('library_rna_free_cdna', 'cDNA-containing mixture after RNA-template digestion',
                         MaterialKind.MOLECULAR, state=pcr_preparation, inferred=True)
    graph.react('library_digest_rna', 'Digest the RNA template before PCR', StepKind.DIGESTION,
                ((hybrid, InputRole.TEMPLATE), (rnases, InputRole.CATALYST)),
                (cdna,), source=completion_source)
    forward = graph.input('library_pcr_forward', 'Illumina kit PCR forward primer; historical strand unassigned', MaterialKind.OLIGO, source=completion_source)
    reverse = graph.input('library_pcr_reverse', 'Illumina kit PCR reverse primer; index assignment unresolved', MaterialKind.OLIGO, source=completion_source)
    phusion = graph.input('library_pcr_polymerase', 'Phusion high-fidelity DNA polymerase', MaterialKind.CATALYST, source=completion_source)
    amplified = graph.product('library_amplified', 'PCR-amplified cDNA before PAGE', MaterialKind.MOLECULAR, state=final)
    graph.react('library_pcr', f'Amplify {PCR_CYCLES} cycles with the inherited kit PCR primers', StepKind.PCR,
                ((cdna, InputRole.TEMPLATE),
                 (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (phusion, InputRole.CATALYST)),
                (amplified,), source=completion_source, geometry=PCRGeometry.unavailable(
                    cdna.state, reason='The DNA template is first-strand cDNA after RNA-template digestion. The copied RA5 region is a source-derived reference; the historical GRO-cap primer pair and occupied sites remain open.'))
    graph.annotate(DetailView("library_pcr", "INFERRED — compatible RP1 footprint",
        "Kruesi prints RP1 for the adjacent GRO-seq library. Its compatible footprint on the copied RA5 reference does not identify the historical GRO-cap primer pair.",
        state=forward_reference_anneal(cdna.state.strands["molecule"])))
    selection = graph.input('library_page_selection', f'inherited non-denaturing PAGE selection above {PAGE_MIN_NT} nt', MaterialKind.SELECTION, source=completion_source)
    band = graph.product('library_page_band', 'Excised PAGE fraction containing library cDNA',
                         MaterialKind.MOLECULAR, state=final)
    short = graph.product('library_short_products', 'DNA outside the selected PAGE range', MaterialKind.WASTE)
    graph.react('library_page', 'Excise the selected PAGE fraction', StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (selection, InputRole.SELECTION)), (band, short),
                source=completion_source, changes_molecule=False)
    graph.discard(short, 'Outside the selected PAGE fraction.')
    elution = graph.input('library_page_elution', 'TE with 300 mM NaCl; rotate overnight',
                          MaterialKind.SELECTION, source=completion_source)
    eluate = graph.product('library_page_eluate', 'Salt eluate from the excised PAGE band',
                           MaterialKind.MOLECULAR, state=band.state)
    spent_gel = graph.product('library_page_gel_remainder', 'Spent PAGE matrix', MaterialKind.WASTE)
    graph.react('library_page_elute', 'Transfer DNA from the gel into the overnight salt eluate',
                StepKind.EXTRACTION, ((band,InputRole.TEMPLATE),(elution,InputRole.SELECTION)),
                (eluate,spent_gel), source=completion_source)
    graph.discard(spent_gel, 'Only the salt eluate proceeds to extraction and precipitation.')
    extraction = graph.input('library_page_workup', 'Extraction and precipitation',
                             MaterialKind.SELECTION, source=completion_source)
    library = graph.product('library_library', 'Recovered GRO-cap library', MaterialKind.LIBRARY, state=final)
    excluded = graph.product('library_page_workup_waste', 'Excluded gel and extraction fractions',
                             MaterialKind.WASTE)
    graph.react('library_page_recovery', 'Extract and precipitate the library from the gel eluate',
                StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (extraction, InputRole.SELECTION)),
                (library, excluded), source=completion_source)
    graph.discard(excluded, 'Outside the recovered sequencing library.')
    graph.sequence(library, SequencingPlan(library=final, primers=(), acquired_roles=ACQUIRED_ROLES,
                                          read_uses={"Read 1": "include"},
                                          limitation=SEQUENCING_UNAVAILABLE))
    graph.annotate(SourceDiscrepancy(
        target="ra3_ligation",title="Deposited protocol volume units differ from the original paper",
        claims=(
            SourceClaim("Kruesi 2013 original PDF Methods pp.22–23, RA3 ligation paragraph",
                        "Prints 2 microlitres of 50% PEG, bringing the mixture to 14 microlitres."),
            SourceClaim("GEO GSE60456/GSE43087 GRO-cap sample extraction protocols and Core2014 ENA construction metadata",
                        "Render the corresponding quantities as 2 ml and 14 ml.")),
        model_choice="Use the original paper for method interpretation; this model assigns neither of those volumes.",
        evidence="The deposited paragraphs otherwise reproduce the same named adapters, reagents and reaction order. The original PDF visibly uses the microlitre symbol.",
        uncertainty="This is an apparent metadata transcription/unit error; no formal source correction is established.",
        slot=AnnotationSlot.INTRO))
    reviewed.extend(('library_rt_primer', 'library_reverse_transcriptase', 'library_rt', 'library_rnases',
                     'library_digest_rna', 'library_pcr_forward', 'library_pcr_reverse', 'library_pcr_polymerase',
                     'library_pcr', 'library_page_selection', 'library_page', 'library_page_elution', 'library_page_elute', 'library_page_workup', 'library_page_recovery', 'library_library'))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _runon_cap_graph(DEFINITION, FINAL_LIBRARY)
