from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import seqprimers as sp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role

KRUESI = 'Kruesi et al., eLife 2013, doi:10.7554/eLife.00808, Methods pp. 22–23'
ILLUMINA = 'Illumina TruSeq Small RNA adapter sequences, document 1000000002694 v22'
CORE_2008 = 'Core et al. 2008 original Science SOM pp. 18–19, inherited explicitly by Kruesi GRO-cap'
SOURCE = 'Core et al., Nature Genetics (2014), doi:10.1038/ng.3142'
TITLE = 'GRO-cap — capped global run-on sequencing'
NOTES = '01_gro_cap.html'
RA3 = il.TRUSEQ_SMALL_RNA_RA3
RA5 = il.TRUSEQ_SMALL_RNA_RA5
RP1_REFERENCE = "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGA"
TRANSCRIPT = role('Nascent transcript interval from its 5′ end')
RTP = Segment('RTP binding the RA3 adapter', revcomp(RA3), inferred=True)
RP1 = Construct((
    Segment('P5', il.P5, 'p5', inferred=True),
    Segment('RP1 3′ footprint', RP1_REFERENCE[len(il.P5):], 'r1', inferred=True),
), name='Compatible Illumina RP1')
RPI = Construct((
    Segment('P7', il.P7, 'p7', inferred=True),
    Segment('Example six-base sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
            feature=feature('grocap.rpi.sample_index', 'sample_index', 'fixed')),
    Segment('RPI 3′ arm', il.TRUSEQ_SMALL_RNA_PCR_ARM, 'r2', inferred=True),
), name='Compatible Illumina RPI family')
READ1 = sp.custom('Read 1', 'Inferred Illumina Small RNA RA5 footprint', RA5, ILLUMINA,
                  'The actual 2014 loaded sequencing oligo is unassigned.')
RT_PROGRAM = ((44, 15), (52, 45))  # Core 2008 original SOM p. 19
PCR_CYCLES = 15
PAGE_MIN_NT = 90  # strictly greater than this threshold
ACQUIRED_ROLES=("Read 1",)


def oligos():
    return (
        f'RA3 — 5′-{RA3}-3′',
        f'RA5 — 5′-{RA5.replace("T", "U")}-3′',
        f'Compatible RTP — 5′-{RTP.top}-3′',
        f'Compatible RP1 — 5′-{RP1.top()}-3′',
        f'Compatible RPI family — 5′-{RPI.top()}-3′',
    )


def _ligate_named_adapter(graph, prefix, template, position, sequence, reviewed):
    """Keep source-named adapter identity and ligating end beside this protocol."""
    label = f'TruSeq RNA {position} adapter ({prefix.upper()})'
    donor = Segment(prefix.upper(), sequence, inferred=True)
    donor_end = '5-prime' if position == '3-prime' else '3-prime'
    donor_scene = Scene()
    donor_scene.strand('adapter', [donor], label=label,
                       mod3='OH' if position == '5-prime' else '')
    donor_scene.ligation_end('adapter', donor.name, kind='single-strand',
                              polarity=donor_end, owner='adapter')
    adapter = graph.input(prefix + '_adapter', label, MaterialKind.ADAPTER, state=donor_scene,
                          source=ILLUMINA, inferred=True)
    ligase = graph.input(prefix + '_ligase', 'T4 RNA ligase I', MaterialKind.CATALYST)
    atp = graph.input(prefix + '_atp', 'ATP supplied to the RNA ligation', MaterialKind.MOLECULAR,
                      source=KRUESI)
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
                            state=molecule(label + '-ligated RNA', parts, junctions=junctions))
    geometry = AdapterLigationGeometry.known(
        'single-strand', template.state, adapter.state,
        statement=f'{KRUESI} names {label} and its ligation position. Illumina Rev C (2011) '
                  f'corroborates the component part number and {ILLUMINA} prints this sequence. '
                  'Exact 2013 reagent-sequence continuity is unverified.')
    graph.react(prefix + '_ligation', 'INFERRED — ligate ' + label + ' using current kit-reference bases',
                StepKind.LIGATION,
                ((template, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (atp, InputRole.STRUCTURAL)), (product,),
                geometry=geometry, source=KRUESI)
    reviewed.extend((prefix + '_adapter', prefix + '_ligase', atp.id, prefix + '_ligation'))
    return product

def reference_library(retained_strand, tagged_rna):
    """Derive both termini from the retained cDNA and compatible primer contacts."""
    first = PrimerExtension(Construct(retained_strand.segs), RP1, len(RP1.segments[-1].top),
                            'RP1 binds the copied RA5 and contributes P5.')
    indexed = PrimerExtension(first.product('RP1 daughter'), RPI, len(RTP.top),
                              'RPI binds the copied RTP interval and contributes P7 and the sample-index region.')
    ra5, transcript, ra3 = tagged_rna.segs
    library = Construct((
        RP1.segments[0],
        Segment('RA5-derived Read 1 site', ra5.top.replace('U', 'T'), 'r1', inferred=True),
        transcript,
        Segment('RA3 copy', ra3.top, 'r2', inferred=True),
        Segment('RPI arm extension', revcomp(RPI.segments[-1].top[:-len(RTP.top)]), inferred=True),
        *complement_segments(RPI.segments[:2], suffix=' copy'),
    ), name='Compatible GRO-cap TAP+ library')
    if not PrimerExtension.matches_reference(
        Construct(complement_segments(indexed.product().segments)), library
    ):
        raise ValueError('The reciprocal kit-reference PCR products must account for both GRO-cap ends')
    return library, first, indexed


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    reviewed = []

    def recover_rna(key, route, state):
        condition = graph.input(key + '_conditions', 'Source organic extraction and precipitation',
                                MaterialKind.CONDITION, source=KRUESI)
        recovered = graph.product(key + '_recovered', 'Recovered RNA after ' + route.label,
                                  MaterialKind.MOLECULAR, state=state)
        removed = graph.product(key + '_reject', 'Excluded workup fractions', MaterialKind.WASTE)
        graph.react(key, 'Extract and recover RNA', StepKind.CLEANUP,
                    ((route, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
                    (recovered, removed), source=KRUESI, changes_molecule=False)
        graph.discard(removed, 'Material outside the retained RNA fraction.')
        reviewed.extend((condition.id, key))
        return recovered

    nuclear_state = molecule('isolated nuclei', (role('Nascent nuclear RNA'),))
    nuclear_state.strand('polymerases', [role('Engaged RNA polymerases')], label='Nuclear enzyme class')
    nuclei = graph.input('nuclei', 'Isolated nuclei from K562 or GM12878 cells',
                         MaterialKind.BIOLOGICAL, state=nuclear_state, primary=True)
    label_name = 'BrUTP'
    # Kruesi 2013 Methods p.21 'NRO reaction': 500 uM ATP/GTP/Br-UTP, 2 uM CTP (+32P-CTP),
    # 1% sarkosyl, 5 min at 30 C; GRO-cap RNA is then NOT base-hydrolysed (p.22).
    label = graph.input('labelled_ntp', 'Br-UTP with ATP, GTP and limiting CTP (1% sarkosyl run-on, 5 min, 30 °C)', MaterialKind.MOLECULAR, source=KRUESI)
    polymerase = graph.input('engaged_polymerase', 'engaged endogenous RNA polymerase', MaterialKind.CATALYST)
    capped = role('capped nascent 5-prime end')
    body = TRANSCRIPT
    runon_state = molecule('labelled run-on RNA', (capped, body))
    runon_state.strands['molecule'].mod3 = 'OH'
    runon_state.ligation_end('molecule', body.name, kind='single-strand',
                             polarity='3-prime', owner='substrate')
    runon = graph.product('runon_rna', 'affinity-labelled nuclear run-on RNA',
                          MaterialKind.MOLECULAR, state=runon_state)
    graph.react('run_on', 'Extend engaged polymerases with ' + label_name, StepKind.RUN_ON, ((nuclei, InputRole.TEMPLATE), (label, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (runon,))
    extracted_runon = recover_rna('extract_runon', runon, runon.state)
    capture_label = 'anti-deoxyBrU agarose beads (Santa Cruz sc-32323-ac)'  # Kruesi p.21 'Bead pre-wash'
    capture = graph.input('runon_capture', capture_label, MaterialKind.SELECTION)
    enriched = graph.product('enriched_runon', 'affinity-enriched run-on RNA', MaterialKind.MOLECULAR, state=runon.state)
    unlabelled = graph.product('unlabelled_rna', 'RNA not extended in the run-on', MaterialKind.WASTE)
    graph.react('enrich_runon', 'Affinity-enrich the non-hydrolysed run-on RNA', StepKind.AFFINITY_CAPTURE,
                ((extracted_runon, InputRole.TEMPLATE), (capture, InputRole.SELECTION)), (enriched, unlabelled))
    graph.discard(unlabelled, 'did not acquire the run-on affinity label')
    reviewed.extend(('nuclei', 'labelled_ntp', 'engaged_polymerase', 'run_on',
                     'runon_capture', 'enrich_runon'))
    ligated3 = _ligate_named_adapter(graph, 'ra3', enriched, '3-prime', RA3, reviewed)
    capture2 = graph.input('second_capture', 'second anti-BrdU affinity capture', MaterialKind.SELECTION)
    enriched2 = graph.product('twice_enriched_rna', 'RA3-ligated run-on RNA after second BrU capture', MaterialKind.MOLECULAR, state=ligated3.state)
    rejected2 = graph.product('second_capture_reject', 'RNA not retained by second BrU capture', MaterialKind.WASTE)
    graph.react('enrich_after_ra3', 'Affinity-enrich RA3-ligated run-on RNA', StepKind.AFFINITY_CAPTURE,
                ((ligated3, InputRole.TEMPLATE), (capture2, InputRole.SELECTION)),
                (enriched2, rejected2), source=KRUESI, changes_molecule=False)
    graph.discard(rejected2, 'not recovered by the second BrU affinity capture')
    terminator = graph.input('terminator', 'Terminator 5-prime phosphate-dependent exonuclease', MaterialKind.CATALYST)
    terminator_selected = graph.product('terminator_selected', 'RNA and Terminator digestion products',
                                        MaterialKind.MOLECULAR, state=enriched2.state)
    graph.react('terminator_digest', 'Degrade uncapped 5-prime-monophosphate RNA', StepKind.DIGESTION,
                ((enriched2, InputRole.TEMPLATE), (terminator, InputRole.CATALYST)),
                (terminator_selected,), source=KRUESI)
    terminator_recovered = recover_rna('extract_terminator', terminator_selected, enriched2.state)
    phosphatase = graph.input('phosphatase', 'Antarctic phosphatase', MaterialKind.CATALYST)
    dephosphorylated = graph.product('dephosphorylated_rna', 'RNA after residual uncapped-end dephosphorylation', MaterialKind.MOLECULAR, state=terminator_selected.state)
    graph.react('dephosphorylate', 'Dephosphorylate residual uncapped 5-prime ends', StepKind.DEPHOSPHORYLATION, ((terminator_recovered, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,), source=KRUESI)
    cap_input = recover_rna('extract_phosphatase', dephosphorylated, dephosphorylated.state)
    tap_input = graph.product('tap_input', 'RNA for the TAP+ library', MaterialKind.MOLECULAR,
                              state=cap_input.state)
    mock_input = graph.product('mock_input', 'RNA for the separate no-TAP control',
                               MaterialKind.MOLECULAR, state=cap_input.state)
    graph.react('split_control', 'Separate the TAP+ and no-TAP aliquots', StepKind.SPLIT,
                ((cap_input, InputRole.TEMPLATE),), (tap_input, mock_input),
                changes_molecule=False, source=KRUESI)
    graph.mark_terminal(Terminal(mock_input.id, Disposition.UNRESOLVED,
                                 'The original method prepares a parallel library without TAP.'))
    tap = graph.input('tap', 'tobacco acid pyrophosphatase', MaterialKind.CATALYST)
    body, ra3 = tap_input.state.strands['molecule'].segs[-2:]
    decapped = molecule('GRO-cap cap-selected RNA', (body, ra3),
                        junctions=((body.name, ra3.name, 'ligation'),))
    decapped.strands['molecule'].mod5 = 'P'
    decapped.ligation_end('molecule', body.name, kind='single-strand',
                          polarity='5-prime', owner='substrate')
    cap_selected = graph.product('cap_selected_rna',
                                 'decapped nascent RNA with ligatable 5-prime monophosphate',
                                 MaterialKind.MOLECULAR, state=decapped)
    graph.react('decap', 'Decap protected RNA ends with TAP', StepKind.CHEMICAL_CONVERSION,
                ((tap_input, InputRole.TEMPLATE), (tap, InputRole.CATALYST)), (cap_selected,),
                source=KRUESI)
    reviewed.extend(('second_capture', 'enrich_after_ra3', 'terminator',
                     'terminator_digest', 'phosphatase', 'dephosphorylate', 'split_control',
                     'tap', 'decap'))
    cap_rna = recover_rna('extract_tap', cap_selected, cap_selected.state)
    ligated5 = _ligate_named_adapter(graph, 'ra5', cap_rna, '5-prime', RA5.replace('T', 'U'), reviewed)
    capture3 = graph.input('third_capture', 'third anti-BrdU affinity capture', MaterialKind.SELECTION)
    enriched3 = graph.product('fully_ligated_enriched', 'RA5/RA3-ligated RNA after third BrU capture', MaterialKind.MOLECULAR, state=ligated5.state)
    rejected3 = graph.product('third_capture_reject', 'RNA not retained by third BrU capture', MaterialKind.WASTE)
    graph.react('enrich_after_ra5', 'Affinity-enrich RA5/RA3-ligated run-on RNA', StepKind.AFFINITY_CAPTURE,
                ((ligated5, InputRole.TEMPLATE), (capture3, InputRole.SELECTION)),
                (enriched3, rejected3), source=KRUESI, changes_molecule=False)
    graph.discard(rejected3, 'not recovered by the third BrU affinity capture')
    reviewed.extend(('third_capture', 'enrich_after_ra5'))
    completion_source = CORE_2008
    rt_primer = graph.input('library_rt_primer', 'Compatible Illumina Small RNA RTP',
                            MaterialKind.OLIGO, state=Construct((RTP,)),
                            source=ILLUMINA, inferred=True)
    rt_enzyme = graph.input('library_reverse_transcriptase', 'SuperScript III', MaterialKind.CATALYST, source=completion_source)
    hybrid_view = Scene()
    tagged_rna = enriched3.state.strands['molecule']
    hybrid_view.strand('RNA template', tagged_rna.segs, label='Double-adapted RNA template')
    rtp, = rt_primer.state.segments
    first_strand = (rtp, tagged_rna.segs[1],
                    Segment('Copied RA5', revcomp(tagged_rna.segs[0].top), inferred=True))
    hybrid_view.anneal('First-strand cDNA', first_strand, to='RNA template',
                       pair=(rtp.name, 'RA3'), unpaired=(TRANSCRIPT.name,),
                       label='Inferred first-strand cDNA')
    hybrid = graph.product('library_cdna', 'reverse-transcribed RNA/cDNA material', MaterialKind.MOLECULAR,
                           state=hybrid_view, inferred=True)
    programme = ', then '.join(f'{temperature}°C for {minutes} min' for temperature, minutes in RT_PROGRAM)
    graph.react('library_rt', 'Reverse-transcribe with the inherited kit primer: ' + programme, StepKind.REVERSE_TRANSCRIPTION,
                ((enriched3, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt_enzyme, InputRole.CATALYST)),
                (hybrid,), source=completion_source)
    rnases = graph.input('library_rnases', 'RNase cocktail and RNase H', MaterialKind.CATALYST, source=completion_source)
    retained_cDNA = hybrid.state.strands['First-strand cDNA']
    pcr_preparation = molecule('Inferred first-strand cDNA after RNA digestion', retained_cDNA.segs)
    pcr_preparation.strand('RNA digest', [role('possible co-carried RNA digestion products')],
                           label='RNA digestion products. Physical separation is unassigned.')
    cdna = graph.product('library_rna_free_cdna', 'cDNA-containing mixture after RNA-template digestion',
                         MaterialKind.MOLECULAR, state=pcr_preparation, inferred=True)
    graph.react('library_digest_rna', 'Digest the RNA template before PCR', StepKind.DIGESTION,
                ((hybrid, InputRole.TEMPLATE), (rnases, InputRole.CATALYST)),
                (cdna,), source=completion_source)
    forward = graph.input('library_pcr_forward', 'Compatible Illumina RP1 primer', MaterialKind.OLIGO,
                          state=RP1, source=ILLUMINA, inferred=True)
    reverse = graph.input('library_pcr_reverse', 'Compatible Illumina RPI family', MaterialKind.OLIGO,
                          state=RPI, source=ILLUMINA, inferred=True)
    phusion = graph.input('library_pcr_polymerase', 'Phusion high-fidelity DNA polymerase', MaterialKind.CATALYST, source=completion_source)
    reference, first_copy, indexed_copy = reference_library(cdna.state.strands['molecule'], tagged_rna)
    final = Scene.duplex(reference.segments, label=reference.name, unpaired=(TRANSCRIPT.name + "'",))
    amplified = graph.product('library_amplified', 'PCR-amplified cDNA before PAGE',
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react('library_pcr', f'Amplify {PCR_CYCLES} cycles with the inherited kit PCR primers', StepKind.PCR,
                ((cdna, InputRole.TEMPLATE),
                 (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                 (phusion, InputRole.CATALYST)),
                (amplified,), source=completion_source, geometry=StrandPCRGeometry(
                    cdna.state, (PCRStrandContact('molecule', forward.id, forward.state, first_copy.anneal_nt),),
                    'RP1 matches first-strand cDNA at copied RA5. Its daughter provides the RPI contact.'))
    for label, extension in (('RP1 bound to the copied RA5 site', first_copy),
                             ('RPI bound to the RP1 daughter', indexed_copy)):
        graph.annotate(DetailView('library_pcr', label, extension.statement, state=extension))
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
    graph.sequence(library, SequencingPlan(library=reference, primers=(READ1,), acquired_roles=ACQUIRED_ROLES,
                                          read_uses={"Read 1": "include"},
                                          unassigned_roles=('Index 1 (i7)',),
                                          limitation='The K562 and GM12878 deposits are single-end HiSeq 2000. '
                                                     'The reported 30-base trimming was performed before alignment. '
                                                     'The actual 2014 kit revision, primer stocks, index architecture '
                                                     'and instrument cycle count remain open.'))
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
    graph.declare_reviewed_scope(reviewed, SOURCE)
    return graph.require_publishable()
