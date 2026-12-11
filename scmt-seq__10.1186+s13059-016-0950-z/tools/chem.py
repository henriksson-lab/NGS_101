"""Hu et al. 2016: native scMT-seq branches; unassigned inherited strands stay roles."""
from chemdraw import complement_segments, Construct, Scene, Segment, revcomp
from protocol_model import molecule, role
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind,
                            SequencingPlan, Terminal, Disposition)
from rt import SMART_HANDLE
import seqprimers as sp

TITLE = 'scMT-seq — transcriptome and DNA methylome'
NOTES = '01_scmt-seq.html'
SOURCE = ('Hu et al., Genome Biology (2016), '
          '<a href="https://doi.org/10.1186/s13059-016-0950-z">doi:10.1186/s13059-016-0950-z</a>; '
          'published PMC4858893 Methods205,215,219.')
SUMMARY = ('The cytosolic library reports transcript abundance. The nuclear scRRBS library '
           'reports genomic methylation through C/T calls after bisulfite conversion and PCR. '
           'The two libraries come from the same cell. Read and index cycles remain unassigned. '
           'The nuclear Methods name HiSeq 2500; GEO sample GSM2026504 names HiSeq 2000.')
SMART_SOURCE = ('Hu et al. Methods, Smart2-seq with SuperScript III substitution; '
                'cited Picelli et al. 2014 doi:10.1038/nprot.2014.006, Reagent Setup and steps 12–14.')
RRBS_SOURCE = "Guo et al. 2015, doi:10.1038/nprot.2015.039, Materials, Table 1 and steps 16–20 and 24–31"
CAVEAT = ('INFERRED — the representative cDNA amplification reference follows the Smart2-seq '
          'oligo architecture from the cited Picelli 2014 protocol. The SuperScript III substitution '
          'and native product variation remain explicit. The methylome reference shows computed '
          'PCR contacts and the inferred common 3′ dT end from the cited Guo adapter options. Study-specific adapter and primer assignments, '
          'Nextera index primers and inter-round methylome handling remain unresolved.')

RNA = Construct([role('native RNA-library end A'), role('transcript/ERCC-derived cDNA insert'),
                 role('native RNA-library end B')], name='scMT transcriptome endpoint')
DNA = Construct([role('native DNA-library end A'),
                 role('nuclear/lambda DNA insert; protected C versus converted-site T after PCR'),
                 role('native DNA-library end B')], name='scMT methylome endpoint')
RP = DP = ()
FINAL_LIBRARIES = (
    ('Transcriptome library', RNA, RP, 'Native Nextera endpoint roles; exact primer strands unassigned.',
     'The study names Nextera library construction; read/index acquisition is unassigned.'),
    ('DNA methylome library', DNA, DP, 'Native scRRBS endpoint roles after two PCR rounds and PAGE.',
     'HiSeq2500 is reported; read/index cycles and exact primer landing remain unassigned.'),
)
READ_SPECS = {name: tuple(sp.read_spec(read, 'unassigned',
               'Study read/index acquisition unassigned in the inspected source scope', 'undetermined')
               for read in ('Read 1', 'Read 2', 'Index 1 (i7)', 'Index 2 (i5)'))
              for name in ('Transcriptome library', 'DNA methylome library')}


def rna_population(stage):
    sc = Scene()
    for identity in ('cytoplasmic RNA', 'ERCC RNA spike-in'):
        sc.strand(identity, [role(identity)], label=identity + '; independent RNA population')
        if stage != 'raw':
            parts = [role('native RT-primer-derived end: ' + identity),
                     role('first-strand copy: ' + identity)]
            if stage == 'switched':
                parts.append(role('template-switch-derived end: ' + identity))
            sc.strand(identity + ' cDNA', parts, label='single-strand cDNA; RNA remains a separate molecule')
    return sc


def representative_switched_cdna():
    # The cited 2014 oligo-dT primer carries the common handle followed by AC.
    # The DNA part of its TSO carries the common handle followed by ACAT.
    return Construct([
        Segment('RT primer common handle', SMART_HANDLE, inferred=True),
        Segment('RT primer linker and dT tract', 'AC' + 'T' * 30, inferred=True),
        role('anchor and variable RNA-derived cDNA'),
        role('variable template-switch junction', inferred=True),
        Segment('copied TSO DNA arm', revcomp(SMART_HANDLE + 'ACAT'), inferred=True),
    ], name='Representative Smart2-seq switched cDNA')



def duplex(parts, label):
    return Scene.duplex(parts, label=label,
                        unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()))


DNA_IDENTITIES = ('nuclear genomic DNA', 'lambda DNA spike-in')


def dna_population(stage):
    sc = Scene()
    for identity in DNA_IDENTITIES:
        sc.strand(identity, [role(identity + ': ' + stage)], label=identity + '; independent population')
    return sc


def prepared_dna_population():
    prepared = Scene()
    for identity in DNA_IDENTITIES:
        body = Segment(identity + ' end-repaired body', 'XXXX', placeholder=True,
                       note='Schematic span; insert sequence and length unassigned')
        opposite, = complement_segments((body,))
        top, bottom = identity + ' top', identity + ' bottom'
        tail, opposite_tail = Segment('top 3′ dA', 'A'), Segment('bottom 3′ dA', 'A')
        label = identity + '; 5′ chemistry unassigned'
        prepared.strand(top, (body, tail), label=label)
        prepared.anneal(bottom, (opposite, opposite_tail), to=top,
                        pair=(opposite.name, body.name), label=label)
        prepared.overhang(top, tail.name, polarity='3-prime', owner='substrate')
        prepared.overhang(bottom, opposite_tail.name, polarity='3-prime', owner='substrate')
    return prepared


def converted_dna():
    sc = Scene()
    for identity in ('nuclear genomic DNA', 'lambda DNA spike-in'):
        for strand in ('strand 1', 'strand 2'):
            sc.strand(identity + strand, [role('native adapter end A: ' + identity),
                      role(identity + ' ' + strand + ': unprotected C→U; protected methyl-C retained'),
                      role('native adapter end B: ' + identity)],
                      label=identity + '; converted physical strand, U before PCR')
    return sc


def delegated_rrbs_contacts():
    qp1 = "AATGATACGGCGACCACCGA"
    qp2 = "CAAGCAGAAGACGGCATACGA"
    reference = Construct([
        Segment("Universal adapter terminal window", "AATGATACGGCGACCACCGA", inferred=True),
        role("adapter and insert interval", inferred=True),
        Segment("Indexed adapter terminal window", "TCGTATGCCGTCTTCTGCTTG", inferred=True),
    ], name="Guo 2015 reference duplex with both terminal adapter windows")
    return PCRGeometry.exact(
        reference, PCRPrimer("Guo 2015 QP1", qp1, inferred=True),
        PCRPrimer("Guo 2015 QP2", qp2, inferred=True),
        statement=f"{RRBS_SOURCE} lists both primers for both PCR rounds. "
                  "These sites are computed on a reference duplex carrying the published adapter "
                  "windows. The study's stock assignment and contact occupancy remain unresolved.")


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cell = g.input('cell', 'one cell', MaterialKind.BIOLOGICAL, primary=True)
    lysis = g.input('lysis', '2% Triton, 20mM NaCl/Tris and RNase inhibitor', MaterialKind.CONDITION)
    ercc = g.input('ercc', 'ERCC RNA spike-in', MaterialKind.MOLECULAR)
    cytosol = g.product('cytosol', 'cytosol and ERCC RNA', MaterialKind.MOLECULAR,
                        state=rna_population('raw'))
    nucleus = g.product('nucleus', 'nucleus pipetted in 0.2µl into 4µl RRBS lysis buffer',
                        MaterialKind.BIOLOGICAL)
    g.react('separate', 'Lyse and physically pipette the nucleus away from cytosol', StepKind.SPLIT,
            ((cell, InputRole.TEMPLATE), (lysis, InputRole.CONDITION), (ercc, InputRole.SPIKE_IN)),
            (cytosol, nucleus))
    rtp = g.input('rt_primer', '1 µL of 10 µM oligo(dT); Picelli 2014 oligo-dT30VN reference', MaterialKind.OLIGO,
                  inferred=True, source=SMART_SOURCE)
    isolation_source = "Hu et al., Isolation of nucleus and cytoplasma from a single DRG neuron"
    prestorage_dntps = g.input('cytosol_dntps', '10 mM dNTP stock added to the cytosol tube; printed volume unit incomplete',
                                MaterialKind.MOLECULAR, source=isolation_source)
    prepared_cytosol = g.product('prepared_cytosol', 'Cytosol with ERCC, oligo(dT) and dNTPs',
                                 MaterialKind.MOLECULAR, state=cytosol.state)
    g.react('prepare_cytosol', 'Add oligo(dT) and dNTPs to the cytosol tube before freezing',
            StepKind.GENERIC, ((cytosol, InputRole.TEMPLATE), (rtp, InputRole.STRUCTURAL),
                               (prestorage_dntps, InputRole.STRUCTURAL)),
            (prepared_cytosol,), changes_molecule=False, source=isolation_source)
    cold = g.input('isolation_storage', 'Brief spin, dry ice, then −80 °C storage',
                   MaterialKind.CONDITION, source=isolation_source)
    stored_cytosol = g.product('stored_cytosol', 'Prepared cytosol recovered from separate storage',
                               MaterialKind.MOLECULAR, state=prepared_cytosol.state)
    stored_nucleus = g.product('stored_nucleus', 'Nucleus in RRBS lysis buffer recovered from separate storage',
                               MaterialKind.BIOLOGICAL, state=nucleus.state)
    g.react('store_cytosol', 'Spin and freeze the prepared cytosol tube', StepKind.THERMAL_TREATMENT,
            ((prepared_cytosol, InputRole.TEMPLATE), (cold, InputRole.CONDITION)),
            (stored_cytosol,), changes_molecule=False, source=isolation_source)
    g.react('store_nucleus', 'Spin and freeze the separate nucleus tube', StepKind.THERMAL_TREATMENT,
            ((nucleus, InputRole.TEMPLATE), (cold, InputRole.CONDITION)),
            (stored_nucleus,), changes_molecule=False, source=isolation_source)
    rt = g.input('rt', 'SuperScript III replaces SuperScript II', MaterialKind.CATALYST)
    copied = g.product('copied', 'first-strand RNA/cDNA mixture', MaterialKind.MOLECULAR,
                       state=rna_population('copied'))
    g.react('reverse_transcribe', 'Reverse-transcribe cytosolic poly(A) RNA and RNA spike-ins',
            StepKind.REVERSE_TRANSCRIPTION, ((stored_cytosol, InputRole.TEMPLATE),
            (rtp, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (copied,))
    tso = g.input('tso', 'Picelli 2014 Smart2-seq TSO reference', MaterialKind.OLIGO,
                  inferred=True, source=SMART_SOURCE)
    reference = representative_switched_cdna()
    switched = g.product('switched', 'template-switched single-strand cDNA reaction',
                         MaterialKind.MOLECULAR, state=rna_population('switched'),
                         chemical_state=reference)
    g.react('template_switch', 'Template-switch nascent cDNA; inherited component sequence unassigned',
            StepKind.TEMPLATE_SWITCHING, ((copied, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
            (rt, InputRole.CATALYST)), (switched,))
    ispcr_ref = Construct([Segment('ISPCR', SMART_HANDLE, inferred=True)], name='Picelli 2014 ISPCR')
    ispcr = g.input('ispcr', 'Single ISPCR primer species from the cited workflow',
                    MaterialKind.OLIGO, state=ispcr_ref, inferred=True, source=SMART_SOURCE)
    pre_pol = g.input('pre_pol', 'Smart2-seq cDNA PCR polymerase', MaterialKind.CATALYST)
    reference = switched.chemical_state
    seed = g.product('preamp_seed', reference.name, MaterialKind.MOLECULAR,
                     state=molecule(reference.name, tuple(reference)),
                     chemical_state=reference, inferred=True)
    companions_view = Scene()
    for name in ('cytoplasmic RNA', 'ERCC RNA spike-in', 'ERCC RNA spike-in cDNA'):
        population = switched.state.strands[name]
        companions_view.strand(name, population.segs, label=population.label)
    companions = g.product('preamp_companions', 'Co-carried RNA and other cDNA classes',
                           MaterialKind.MOLECULAR, state=companions_view)
    g.react('preamp_classes', 'Track a switched cDNA class in the mixed preparation',
            StepKind.GENERIC, ((switched, InputRole.TEMPLATE),), (seed, companions),
            changes_molecule=False)
    first = PrimerExtension(reference, ispcr_ref, len(SMART_HANDLE),
                            'ISPCR lands on the copied DNA arm of the cited template-switch oligo.')
    first_ref = first.product('Representative first ISPCR copy')
    first_copy = g.product('ispcr_first_copy', first_ref.name, MaterialKind.MOLECULAR,
                           state=molecule(first_ref.name, tuple(first_ref)),
                           chemical_state=first_ref, inferred=True)
    g.react('ispcr_copy_tso', 'INFERRED — extend ISPCR on the copied TSO arm',
            StepKind.EXTENSION, ((seed, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                 (pre_pol, InputRole.CATALYST)), (first_copy,), geometry=first)
    second = PrimerExtension(first_ref, ispcr_ref, len(SMART_HANDLE),
                             'The same ISPCR oligo lands on the newly copied RT-primer handle.')
    amplicon = second.product('Representative duplex with two ISPCR sites')
    paired = g.product('ispcr_duplex', amplicon.name, MaterialKind.MOLECULAR,
                       state=amplicon, inferred=True)
    g.react('ispcr_copy_rt', 'INFERRED — extend ISPCR on the copied RT-primer handle',
            StepKind.EXTENSION, ((first_copy, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                 (pre_pol, InputRole.CATALYST)), (paired,), geometry=second)
    geometry = PCRGeometry.symmetric(
        amplicon, PCRPrimer('ISPCR', SMART_HANDLE, len(SMART_HANDLE), inferred=True),
        statement='Both inward sites on the representative duplex use the same ISPCR oligo.')
    g.annotate(DetailView(paired.id, 'INFERRED — opposing ISPCR sites',
                          geometry.statement, state=geometry.rows()))
    amplified = g.product('amplified', 'amplified cDNA', MaterialKind.MOLECULAR, state=amplicon,
                          inferred=True)
    residual = g.product('rna_residual', 'RNA templates and other products; physical fate unassigned',
                         MaterialKind.MOLECULAR)
    g.react('preamp', 'Amplify the representative duplex class in the same reaction',
            StepKind.PCR, ((paired, InputRole.TEMPLATE), (companions, InputRole.TEMPLATE),
                           (ispcr, InputRole.STRUCTURAL), (pre_pol, InputRole.CATALYST)),
            (amplified, residual), geometry=geometry, source=SMART_SOURCE)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                    reason='Nonamplification does not establish RNA destruction or physical removal.'))
    recovery = g.input('cdna_recovery', 'cDNA purification conditions; implementation unassigned', MaterialKind.CONDITION)
    purified = g.product('purified_cdna', 'purified amplified cDNA', MaterialKind.MOLECULAR, state=amplicon)
    waste = g.product('cdna_waste', 'cDNA purification non-retained fraction; composition unassigned', MaterialKind.WASTE)
    g.react('purify_cdna', 'Purify amplified cDNA', StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (purified, waste))
    g.mark_terminal(Terminal(waste.id, Disposition.DISCARD, reason='Physical purification non-retained fraction.'))
    amount = g.input('cdna_amount', '0.1ng purified cDNA', MaterialKind.CONDITION)
    aliquot = g.product('cdna_aliquot', '0.1ng cDNA tagmentation input', MaterialKind.MOLECULAR, state=amplicon)
    rest = g.product('remaining_cdna', 'amplified cDNA outside selected aliquot', MaterialKind.MOLECULAR)
    g.react('take_cdna', 'Take 0.1ng amplified/purified cDNA', StepKind.SAMPLING,
            ((purified, InputRole.TEMPLATE), (amount, InputRole.CONDITION)), (aliquot, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, reason='Remaining aliquot is outside selected library route.'))
    transposome = g.input('transposome', 'Nextera loaded adapters; native strands unassigned', MaterialKind.ADAPTER)
    tn5 = g.input('tn5', 'Nextera Tn5', MaterialKind.CATALYST)
    tagged_state = Scene()
    retained_insert, = (part for part in aliquot.state
                        if "anchor and variable RNA-derived cDNA" in part.name)
    tagged_state.strand('tagmented cDNA', (
        role('Transferred adapter region'), retained_insert, role('Opposite adapter region'),
    ), label='Representative Nextera-tagged cDNA before library amplification')
    paired_insert, = complement_segments((retained_insert,))
    tagged_state.anneal('cDNA complement', (paired_insert,), to='tagmented cDNA',
                        pair=(paired_insert.name, retained_insert.name),
                        unpaired=(paired_insert.name,))
    tagged_state.note('tagmented cDNA', 'Only the paired interval of the original cDNA is shown. '
                      'The study does not assign the transferred strand sequences, junctions or gap geometry.')
    tagged = g.product('tagged', 'Nextera-tagged cDNA before library PCR', MaterialKind.MOLECULAR,
                       state=tagged_state)
    g.react('tagment', 'Tagment selected cDNA with Nextera', StepKind.TAGMENTATION,
            ((aliquot, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
             (tn5, InputRole.CATALYST)), (tagged,))
    rna_f = g.input('rna_f', 'native RNA-library PCR primer A', MaterialKind.OLIGO)
    rna_r = g.input('rna_r', 'native RNA-library PCR primer B', MaterialKind.OLIGO)
    rna_pol = g.input('rna_pol', 'Nextera library PCR polymerase', MaterialKind.CATALYST)
    rna_product_state = Scene()
    _, insert, _ = tagged.state.strands['tagmented cDNA'].segs
    rna_product_state.strand('amplified library strand', (RNA.segments[0], insert, RNA.segments[-1]))
    opposite_insert, = complement_segments((insert,))
    rna_product_state.anneal('amplified cDNA complement', (opposite_insert,),
                             to='amplified library strand', pair=(opposite_insert.name, insert.name),
                             unpaired=(opposite_insert.name,))
    rna_product_state.note('amplified library strand',
                           'The paired cDNA insert is shown with symbolic native PCR arms.')
    rna_pcr_product = g.product('rna_pcr_product', 'Amplified Nextera RNA library',
                                MaterialKind.MOLECULAR, state=rna_product_state)
    g.react('rna_pcr', 'Complete native Nextera library; cycle count unassigned', StepKind.PCR,
            ((tagged, InputRole.TEMPLATE), (rna_f, InputRole.STRUCTURAL),
             (rna_r, InputRole.STRUCTURAL), (rna_pol, InputRole.CATALYST)), (rna_pcr_product,),
            geometry=PCRGeometry.unavailable(tagged.state, reason='Actual tagged cDNA input; native gap/PCR geometry unassigned.'))
    bioanalyzer = g.input('rna_bioanalyzer', 'Agilent Bioanalyzer 2100', MaterialKind.CONDITION)
    rna_qc = g.product('rna_qc', 'RNA library material used for quality assessment',
                       MaterialKind.QC, state=rna_pcr_product.state)
    rna_library = g.product('rna_library', RNA.name, MaterialKind.LIBRARY, state=rna_pcr_product.state)
    g.react('rna_library_qc', 'Assess the RNA library with the Bioanalyzer',
            StepKind.SAMPLING,
            ((rna_pcr_product, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (rna_library, rna_qc), changes_molecule=False)
    g.mark_terminal(Terminal(rna_qc.id, Disposition.QC,
                             reason='The QC amount and reported trace are unassigned.'))

    rrbs_lysis = g.input('rrbs_lysis', 'RRBS nuclear DNA-release conditions', MaterialKind.CONDITION)
    genome = g.product('genome', 'released nuclear genomic DNA', MaterialKind.MOLECULAR,
                       state=duplex([role('released nuclear genomic DNA')], 'genomic DNA before lambda addition'))
    g.react('release_dna', 'Release DNA from separated nucleus', StepKind.EXTRACTION,
            ((stored_nucleus, InputRole.TEMPLATE), (rrbs_lysis, InputRole.CONDITION)), (genome,))
    lambda_dna = g.input('lambda', 'lambda DNA spike-in', MaterialKind.MOLECULAR)
    mspi = g.input('mspi', 'MspI', MaterialKind.CATALYST)
    fragments = g.product('fragments', 'MspI-digested genomic and lambda DNA', MaterialKind.MOLECULAR,
                          state=dna_population('MspI-digested DNA'))
    g.react('digest', 'MspI digest with independent lambda DNA spike-in', StepKind.DIGESTION,
            ((genome, InputRole.TEMPLATE), (lambda_dna, InputRole.SPIKE_IN),
             (mspi, InputRole.CATALYST)), (fragments,))
    prep = g.input('endprep', 'source-named end-repair/dA-tailing reagents; enzyme identities unassigned', MaterialKind.CATALYST)
    prepared = g.product('prepared', 'end-repaired and 3′-dA-tailed DNA', MaterialKind.MOLECULAR,
                         state=prepared_dna_population())
    g.react('prepare_ends', 'End repair and dA tailing', StepKind.END_REPAIR,
            ((fragments, InputRole.TEMPLATE), (prep, InputRole.CATALYST)), (prepared,))
    adapter_geometry = reported_adapter_end(
        'scRRBS adapter', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        inferred=True,
        statement='Both adapter options in the cited scRRBS method use a 3′ dT for the '
                  '3′ dA-tailed duplex. The study stock, physical adapter body, index and '
                  'sealed junction remain open.',
    )
    adapters = g.input('adapters', 'scRRBS adaptor; study stock and index unassigned',
                       MaterialKind.ADAPTER, state=adapter_geometry.scenes[0], inferred=True,
                       source=RRBS_SOURCE + "; TruSeq DNA guide 15026486 Rev. C, pp. 27 and 67.")
    ligase = g.input('ligase', 'T4 DNA ligase in the cited scRRBS procedure',
                     MaterialKind.CATALYST, source=RRBS_SOURCE)
    joined = Scene()
    for identity in DNA_IDENTITIES:
        body, tail = prepared.state.strands[identity + ' top'].segs
        adapter_arm = role(identity + ': source scRRBS adapter continuation', inferred=True)
        joined.strand(identity, (body, tail, adapter_arm),
                       label='INFERRED — representative strand of ' + identity)
        joined.junction(identity, tail.name, adapter_arm.name, 'Selected fragment–adapter bond')
    ligated = g.product('ligated', 'adapter-ligated genomic/lambda fragments', MaterialKind.MOLECULAR,
                        state=joined, inferred=True)
    donor, = adapters.state.overhangs
    recipient_ends = tuple(end for end in prepared.state.overhangs if end.strand.endswith(' top'))
    ligation_geometry = AdapterLigationGeometry.known(
        'cohesive', prepared.state, adapters.state, statement=adapter_geometry.statement,
        contact_pairs=tuple((donor, end) for end in recipient_ends))
    g.react('ligate', 'INFERRED common adapter end — ligate scRRBS adaptors', StepKind.LIGATION,
            ((prepared, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,),
            geometry=ligation_geometry)
    rrbs_end = Scene()
    indexed = Segment("Indexed 5′ end", "GATCGGAAGAGC", inferred=True)
    universal = Segment("Universal paired end", revcomp(indexed.top), inferred=True)
    d_t = Segment("Universal adapter 3′ dT", "T", inferred=True,
                  note="Table 1 specifies a terminal phosphorothioate bond.")
    rrbs_end.strand("indexed", [indexed], mod5="p", label="Indexed adapter window")
    rrbs_end.anneal("universal", [universal, d_t], to="indexed",
                     pair=(universal.name, indexed.name), unpaired=(d_t.name,),
                     label="Universal adapter window")
    rrbs_end.ligation_end("universal", d_t.name, kind="cohesive", polarity="3-prime",
                          owner="adapter")
    g.annotate(DetailView(
        ligated.id, "INFERRED — Cited scRRBS adapter end reference",
        RRBS_SOURCE + ". The strands show the local end of the Table 1 methylated "
        "adapter design. The selected Hu adapter stock and exact junction remain open.",
        state=rrbs_end.rows(),
    ))
    heat = g.input('ligation_inactivation_heat', 'Heat inactivation in cited scRRBS step 19',
                   MaterialKind.CONDITION, source=RRBS_SOURCE)
    inactivated = g.product('ligation_inactivated', 'Adapter ligation mixture after enzyme inactivation',
                            MaterialKind.MOLECULAR, state=ligated.state)
    g.react('inactivate_ligase', 'Heat-inactivate ligase before bisulfite conversion',
            StepKind.THERMAL_TREATMENT,
            ((ligated, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (inactivated,),
            source='Hu et al., single-nucleus RRBS Methods; Guo et al. 2015 steps 19–20.')
    bs = g.input('bisulfite', 'bisulfite conversion conditions', MaterialKind.CONDITION)
    converted = g.product('converted', 'physical bisulfite-converted single strands', MaterialKind.MOLECULAR,
                          state=converted_dna())
    g.react('convert', 'Bisulfite convert adapted DNA; unprotected C→U before PCR', StepKind.CHEMICAL_CONVERSION,
            ((inactivated, InputRole.TEMPLATE), (bs, InputRole.CONDITION)), (converted,))
    bs_recovery = g.input('bs_recovery', 'converted-DNA purification conditions', MaterialKind.CONDITION)
    recovered = g.product('recovered_bs', 'purified converted DNA', MaterialKind.MOLECULAR, state=converted.state)
    waste = g.product('bs_waste', 'conversion purification non-retained fraction', MaterialKind.WASTE)
    g.react('purify_bs', 'Purify bisulfite-converted DNA', StepKind.CLEANUP,
            ((converted, InputRole.TEMPLATE), (bs_recovery, InputRole.CONDITION)), (recovered, waste))
    g.mark_terminal(Terminal(waste.id, Disposition.DISCARD, reason='Source-described purification non-retained fraction.'))
    dna_f = g.input('dna_f', 'first-round native scRRBS PCR primer A', MaterialKind.OLIGO)
    dna_r = g.input('dna_r', 'first-round native scRRBS PCR primer B', MaterialKind.OLIGO)
    dna_pol = g.input('dna_pol', 'scRRBS PCR polymerase; identity unassigned', MaterialKind.CATALYST)
    copied_core = Segment('PCR-copied methylome interval', 'X' * 24, placeholder=True,
                          note='Converted U positions give ordinary T/A pairs in PCR copies.')
    round1_state = Scene()
    round1_state.strand('methylome copy',
                        (role('native DNA PCR end A'), copied_core, role('native DNA PCR end B')),
                        label='Representative first-round PCR DNA')
    copied_complement, = complement_segments((copied_core,))
    round1_state.anneal('methylome copy complement', (copied_complement,), to='methylome copy',
                        pair=(copied_complement.name, copied_core.name))
    for name, strand in recovered.state.strands.items():
        round1_state.strand(name, strand.segs, label='Possible original converted strand; transfer unassigned')
    reference = delegated_rrbs_contacts()
    # The Guo comparison is a separate strand class within this regional view.
    # Preserve the study's unresolved amplicon and original converted strands above.
    comparator = reference.template.segments
    round1_state.strand(
        "Guo 2015 reference strand", comparator,
        label="INFERRED — conditional Guo comparator compatible with a first-round daughter",
    )
    comparator_opposite = complement_segments(comparator)
    round1_state.anneal(
        "Guo 2015 reference complement", comparator_opposite,
        to="Guo 2015 reference strand", pair=(comparator_opposite[-1].name, comparator[0].name),
        unpaired=tuple(part.name for part in comparator_opposite if part.is_role_token()),
    )
    round1 = g.product('round1', 'first-round DNA amplicons; second-round handoff unassigned',
                       MaterialKind.MOLECULAR, state=round1_state)
    first_cycles = g.input('first_cycles', '20 cycles in the first methylome PCR',
                           MaterialKind.CONDITION, source=SOURCE)
    g.react('dna_pcr1', 'Amplify the converted DNA in the first methylome PCR', StepKind.PCR,
            ((recovered, InputRole.TEMPLATE), (dna_f, InputRole.STRUCTURAL),
             (dna_r, InputRole.STRUCTURAL), (dna_pol, InputRole.CATALYST),
             (first_cycles, InputRole.CONDITION)), (round1,),
            geometry=PCRGeometry.unavailable(
                recovered.state,
                reason="The recovered input comprises bisulfite-converted single strands. "
                       "The Guo 2015 duplex illustration does not establish a first-copy contact "
                       "on this preparation."))
    qp1 = Construct([Segment('Guo 2015 QP1', reference.forward.sequence, inferred=True)])
    qp2 = Construct([Segment('Guo 2015 QP2', reference.reverse.sequence, inferred=True)])
    second_f = g.input('second_f', 'Second-round primer A, shown as a Guo QP1 comparator',
                       MaterialKind.OLIGO, state=qp1, inferred=True, source=RRBS_SOURCE)
    second_r = g.input('second_r', 'Second-round primer B, shown as a Guo QP2 comparator',
                       MaterialKind.OLIGO, state=qp2, inferred=True, source=RRBS_SOURCE)
    second_pol = g.input('second_pol', 'Second-round methylome PCR polymerase; study stock unassigned',
                         MaterialKind.CATALYST)
    g.declare_reviewed_scope((second_pol.id,),
        'scMT-seq Methods and cited Guo et al. 2015 Steps 24–31, separate PCR rounds.')
    round2_state = duplex(list(DNA), "Second-round ordinary DNA library product")
    round2_state.strand(
        "co-carried reaction material", [role("Possible first-round DNA and original template carryover")],
        label="Independent molecular populations")
    round2 = g.product('round2', 'second-round methylome amplicons', MaterialKind.MOLECULAR,
                       state=round2_state)
    second_cycles = g.input('second_cycles', '12 cycles in the second methylome PCR',
                            MaterialKind.CONDITION, source=SOURCE)
    g.declare_reviewed_scope((first_cycles.id, second_cycles.id), SOURCE)
    g.react('dna_pcr2', 'Amplify the first-round DNA in the second methylome PCR', StepKind.PCR,
            ((round1, InputRole.TEMPLATE), (second_f, InputRole.STRUCTURAL),
             (second_r, InputRole.STRUCTURAL), (second_pol, InputRole.CATALYST),
             (second_cycles, InputRole.CONDITION)), (round2,),
            geometry=StrandPCRGeometry(
                round1.state, (
                    PCRStrandContact('Guo 2015 reference complement', second_f.id, qp1, len(qp1)),
                    PCRStrandContact('Guo 2015 reference strand', second_r.id, qp2, len(qp2)),
                ), "Both published primers for the cited Guo second round pair on the incoming comparator. "
                   "The modified study preparation's actual primer stocks, binding sites and inter-round "
                   "handling remain unresolved.",
            ))
    g.annotate(DetailView(round1.id, "INFERRED — QP1 and QP2 contacts on the cited RRBS reference",
                          reference.statement, state=reference.rows()))
    page = g.input('page', 'PAGE selection of180–500bp', MaterialKind.SELECTION)
    selected = g.product(
        'selected_page_interval', 'Selected DNA-bearing PAGE interval',
        MaterialKind.MOLECULAR,
        state=duplex(round2.state.strands['top'].segs, "Representative recovered methylome duplex"),
    )
    rejected = g.product('page_rejected', 'DNA outside selected PAGE fraction', MaterialKind.WASTE)
    g.react('page_select', 'Select the 180–500 bp PAGE interval', StepKind.SELECTION,
            ((round2, InputRole.TEMPLATE), (page, InputRole.SELECTION)), (selected, rejected),
            changes_molecule=False)
    g.mark_terminal(Terminal(rejected.id, Disposition.DISCARD, reason='Outside the recovered PAGE interval.'))
    recovery = g.input('page_recovery', 'Post-PAGE DNA purification; formulation unspecified',
                       MaterialKind.SELECTION)
    dna_library = g.product('dna_library', DNA.name, MaterialKind.LIBRARY, state=selected.state)
    residue = g.product('page_recovery_residue', 'Material excluded during post-PAGE purification',
                        MaterialKind.WASTE)
    g.react('purify_page_fraction', 'Purify DNA from the selected PAGE interval', StepKind.CLEANUP,
            ((selected, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)), (dna_library, residue),
            changes_molecule=False)
    g.discard(residue, 'Excluded from the recovered library; composition unspecified.')
    rna_source = "Hou et al. published Methods, Single-cell RNA-seq, PMC4858893 line 215"
    rna_submission = g.product('submitted_cytosol_library', 'Cytosolic library retained for sequencing',
                               MaterialKind.LIBRARY, state=rna_library.state)
    g.react('submit_cytosol_library', 'Submit the recovered cytosolic library',
            StepKind.GENERIC, ((rna_library, InputRole.TEMPLATE),), (rna_submission,),
            changes_molecule=False, source=rna_source)
    g.declare_reviewed_scope(('submit_cytosol_library', rna_submission.id), rna_source)
    g.sequence(rna_submission, SequencingPlan(
        library=RNA, acquisition='unspecified',
        limitation='The source names MiSeq for the separate merge-and-split experiment. '
                   'GEO GSM2026393/SRX1514125 identifies one cytosolic RNA deposit. '
                   'The represented RNA endpoint has no assigned read roles or cycle counts.',
    ))
    dna_source = "Hou et al. published Methods, Single-nucleus RRBS, PMC4858893 line 219"
    instrument = g.input('rrbs_acquisition', 'Nuclear RRBS method reports HiSeq 2500',
                         MaterialKind.CONDITION, source=dna_source)
    dna_submission = g.product('submitted_nuclear_library', 'Nuclear RRBS library presented for sequencing',
                               MaterialKind.LIBRARY, state=dna_library.state)
    g.react('submit_nuclear_library', 'Present the recovered nuclear RRBS fraction for sequencing',
            StepKind.GENERIC, ((dna_library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (dna_submission,), changes_molecule=False, source=dna_source)
    g.declare_reviewed_scope((instrument.id, 'submit_nuclear_library', dna_submission.id), dna_source)
    g.sequence(dna_submission, SequencingPlan(
        library=DNA, acquisition='unspecified',
        limitation='GEO GSM2026504/SRX1514236 identifies nuclear RRBS Nucleus-6 on HiSeq 2000; '
                   'the defining Methods report HiSeq 2500 for the nuclear-library method. '
                   'The common recovered molecular class is shown. Selected instrument cycles '
                   'and exact physical primer sites remain open.',
    ))
    g.declare_reviewed_scope((
        'cell','lysis','ercc','separate','cytosol','nucleus','rt_primer','cytosol_dntps','prepare_cytosol','isolation_storage',
        'store_cytosol','store_nucleus','rt','reverse_transcribe',
        'copied','tso','template_switch','switched','ispcr','pre_pol','preamp_classes','ispcr_copy_tso','ispcr_copy_rt','preamp','amplified',
        'cdna_recovery','purify_cdna','purified_cdna','cdna_amount','take_cdna','cdna_aliquot',
        'transposome','tn5','tagment','tagged','rna_f','rna_r','rna_pol','rna_pcr','rna_pcr_product',
        'rna_bioanalyzer','rna_library_qc','rna_qc','rna_library',
        'rrbs_lysis','release_dna','genome','lambda','mspi','digest','fragments','endprep',
        'prepare_ends','prepared','adapters','ligase','ligate','ligated','ligation_inactivation_heat','inactivate_ligase','bisulfite','convert',
        'converted','bs_recovery','purify_bs','recovered_bs','dna_f','dna_r','dna_pol',
        'dna_pcr1','round1','second_f','second_r','dna_pcr2','round2','page','page_select','page_recovery','purify_page_fraction','dna_library'), SOURCE)
    return g.require_publishable()
