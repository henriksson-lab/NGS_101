"""Hu et al. 2016: native scMT-seq branches; unassigned inherited strands stay roles."""
from dataclasses import replace
from chemdraw import complement_segments, Construct, Scene, Segment, feature, revcomp
from protocol_model import molecule, role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind,
                            SequencingPlan, Terminal, Disposition)
from rt import SMART_HANDLE
import seqprimers as sp
import nextera as nx
import illumina as il

TITLE = 'scMT-seq — transcriptome and DNA methylome'
NOTES = '01_scmt-seq.html'
SOURCE = ('Hu et al., Genome Biology (2016), '
          '<a href="https://doi.org/10.1186/s13059-016-0950-z">doi:10.1186/s13059-016-0950-z</a>; '
          'published PMC4858893 Methods205,215,219.')
SMART_SOURCE = ('Hu et al. Methods, Smart2-seq with SuperScript III substitution; '
                'cited Picelli et al. 2014 doi:10.1038/nprot.2014.006, Reagent Setup and steps 12–14.')
NEXT_SOURCE = (
    "Hu et al. cytosolic Methods; Picelli et al. 2014 §§28–36 identify Nextera XT, "
    "N5xx/N7xx and the first 72 °C extension; Illumina Nextera adapter-sequence reference."
)
RRBS_SOURCE = "Guo et al. 2015, doi:10.1038/nprot.2015.039, Materials, Table 1 and steps 16–20 and 24–31"
CAVEAT = (
    "The cytosolic model follows the cited Picelli Nextera XT workflow after the Hu "
    "SuperScript III substitution and 0.1 ng cDNA allocation. The nuclear model follows "
    "the methylated Guo Table 1 option and the Hu 20- and 12-cycle PCRs. Historical "
    "stocks, Cytosol-6 barcode members and index acquisitions remain open. The nuclear "
    "Hu Methods name HiSeq 2500; the matched Nucleus-6 GEO and ENA record names HiSeq 2000."
)
RNA_ARCHIVE = DepositedReadLayout(
    "SRR3082214", (("Read 1", 51),), "https://www.ebi.ac.uk/ena/browser/view/SRR3082214")
DNA_ARCHIVE = DepositedReadLayout(
    "SRR3309845", (("Read 1", 100),), "https://www.ebi.ac.uk/ena/browser/view/SRR3309845")
RNA_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "I1", "I2"))
DNA_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "I1"))
RNA_I5 = feature("scmt.rna.i5", "sample_index", "unknown")
RNA_I7 = feature("scmt.rna.i7", "sample_index", "unknown")
DNA_I7 = feature("scmt.nucleus6.i7", "sample_index", "fixed")
RNA_F = Construct((
    Segment("P5", nx.P5, "p5", inferred=True),
    Segment("N5xx index", "N" * 8, "cbc", placeholder=True, feature=RNA_I5),
    Segment("S5 annealing arm", nx.S5, "r1", inferred=True),
), name="Inferred Nextera XT N5xx primer family")
RNA_R = Construct((
    Segment("P7", nx.P7, "p7", inferred=True),
    Segment("N7xx index", "N" * 8, "cbc", placeholder=True, feature=RNA_I7),
    Segment("S7 annealing arm", nx.S7, "r2", inferred=True),
), name="Inferred Nextera XT N7xx primer family")

RRBS_UNIVERSAL = (
    Segment("P5 extension", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
    Segment("Read 1 arm up to the terminal dT", il.TRUSEQ_READ1[:-1], "r1", inferred=True),
    Segment("Universal adapter dT", "T", inferred=True),
)
RRBS_INDEXED = (
    Segment("Indexed adapter Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
    Segment("Nucleus-6 index", "TTAGGC", "cbc", inferred=True, feature=DNA_I7),
    Segment("P7 complement", il.P7_RC, "p7", inferred=True),
)
QP1 = Construct((Segment("QP1", "AATGATACGGCGACCACCGA", inferred=True),), name="Guo QP1")
QP2 = Construct((Segment("QP2", "CAAGCAGAAGACGGCATACGA", inferred=True),), name="Guo QP2")
RRBS_INSERT = role("Methylome insert")
RRBS_TAIL = Segment("Ligation-derived dA", "A", inferred=True)


def rrbs_product(insert):
    return (*RRBS_UNIVERSAL, insert, RRBS_TAIL, *RRBS_INDEXED)


DNA = Construct(rrbs_product(RRBS_INSERT), name="Inferred scMT methylome library")


def rrbs_adapter_scene():
    """Guo Table 1 option with the 12-base stem and terminal dT."""
    sc = Scene()
    stem = Segment("Universal adapter stem", il.TRUSEQ_READ1[-13:-1], inferred=True)
    split = len(stem)
    indexed = (
        Segment("Indexed pairing stem", il.INDEX1_PRIMER[:split], inferred=True),
        Segment("Indexed arm beyond the stem", il.INDEX1_PRIMER[split:], inferred=True),
        *RRBS_INDEXED[1:],
    )
    # The 3′ T in the printed universal order is the overhang, already part of Read 1.
    universal = (
        *RRBS_UNIVERSAL[:1],
        Segment("Universal arm before the stem", il.TRUSEQ_READ1[:-13], inferred=True),
        stem,
        RRBS_UNIVERSAL[-1],
    )
    sc.strand("Universal", universal, label="Inferred methylated universal adapter")
    sc.anneal("Indexed", indexed, to="Universal",
              pair=("Indexed pairing stem", stem.name),
              unpaired=tuple(part.name for part in indexed[1:]),
              label="Inferred methylated Guo Index 3-compatible adapter", mod5="P")
    sc.ligation_end("Universal", RRBS_UNIVERSAL[-1].name, kind="cohesive", polarity="3-prime",
                    owner="adapter", text="Terminal dT")
    return sc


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
    for identity in DNA_IDENTITIES:
        for copy in (1, 2):
            insert = role(identity + ": unprotected C→U; protected methyl-C retained")
            sc.strand(f"{identity} {copy}", rrbs_product(insert),
                      label="Inferred Guo protected adapter ends on a converted single strand")
    return sc


def rrbs_copies():
    """Track fixed flanks through reciprocal copying of the protected end model."""
    first = PrimerExtension(
        DNA, QP2, len(QP2),
        "QP2 binds the indexed adapter terminal window and copies the converted strand.",
    )
    second = PrimerExtension(
        first.product("Representative first QP2 copy"), QP1, len(QP1),
        "QP1 copies the first daughter with the complementary end.",
    )
    if not PrimerExtension.matches_reference(second.product(), DNA):
        raise ValueError("The cited RRBS PCR must preserve both ligated terminal arms")
    return first, second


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
    rt_order = Construct((
        Segment('Common RT-primer arm', SMART_HANDLE + 'AC', inferred=True),
        Segment('dT30 tract', 'T' * 30, inferred=True),
        Segment('Terminal VN anchor', 'VN', placeholder=True),
    ), name='Picelli 2014 oligo-dT30VN')
    rtp = g.input('rt_primer', '1 µL of 10 µM oligo(dT); inferred Picelli 2014 dT30VN',
                  MaterialKind.OLIGO, state=rt_order, inferred=True, source=SMART_SOURCE)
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
    tso_order = Construct((
        Segment('Common TSO arm', SMART_HANDLE + 'ACAT', inferred=True),
        Segment('Template-switch guanosines', 'GGG', note='The first two are rG and the final G is LNA.',
                inferred=True),
    ), name='Picelli 2014 TSO order')
    tso = g.input('tso', 'Inferred Picelli 2014 Smart2-seq TSO', MaterialKind.OLIGO,
                  state=tso_order, inferred=True, source=SMART_SOURCE)
    reference = representative_switched_cdna()
    switched = g.product('switched', 'template-switched single-strand cDNA reaction',
                         MaterialKind.MOLECULAR, state=rna_population('switched'),
                         chemical_state=reference)
    g.react('template_switch', 'Template-switch nascent cDNA with the inferred TSO',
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
    aliquot = g.product('cdna_aliquot', 'cDNA aliquot for tagmentation', MaterialKind.MOLECULAR, state=amplicon)
    rest = g.product('remaining_cdna', 'amplified cDNA outside selected aliquot', MaterialKind.MOLECULAR)
    g.react('take_cdna', 'Take an aliquot of the purified cDNA', StepKind.SAMPLING,
            ((purified, InputRole.TEMPLATE), (amount, InputRole.CONDITION)), (aliquot, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, reason='Remaining aliquot is outside selected library route.'))
    s5 = (Segment("Transferred S5", nx.S5, "r1", inferred=True),
          Segment("Transferred mosaic end A", nx.ME, "me", inferred=True))
    s7 = (Segment("Transferred S7", nx.S7, "r2", inferred=True),
          Segment("Transferred mosaic end B", nx.ME, "me", inferred=True))
    loaded = Scene()
    for strand, oligo in (("S5", s5), ("S7", s7)):
        loaded.strand(strand, oligo, label="Inferred Nextera transfer arm")
        short = Segment(strand + " short mosaic-end partner", nx.ME_RC, "me", inferred=True)
        loaded.anneal(strand + " short", (short,), to=strand,
                      pair=(short.name, oligo[-1].name), mod5="P")
    transposome = g.input('transposome', 'Inferred Nextera XT loaded adapter arms',
                          MaterialKind.ADAPTER, state=loaded, source=NEXT_SOURCE, inferred=True)
    tn5 = g.input('tn5', 'Nextera Tn5', MaterialKind.CATALYST)
    retained_insert, = (part for part in aliquot.state
                        if "anchor and variable RNA-derived cDNA" in part.name)
    retained_insert = replace(retained_insert, name="Transcript-derived cDNA insert")
    tagged_state = Scene()
    tagged_state.strand('S5-tagged strand', (*s5, retained_insert),
                        label='Inferred partial S5-tagged cDNA strand')
    tagged_state.strand('S7-tagged reciprocal strand', (*s7, retained_insert),
                        label='Inferred partial reciprocal S7-tagged cDNA strand')
    tagged = g.product('tagged', 'Nextera-tagged cDNA before library PCR',
                       MaterialKind.MOLECULAR, state=tagged_state, inferred=True)
    g.react('tagment', 'Tagment selected cDNA with Nextera',
            StepKind.TAGMENTATION,
            ((aliquot, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
             (tn5, InputRole.CATALYST)), (tagged,), source=NEXT_SOURCE,
            reason='Partial views carry the transferred arms and omit the short strands and recessed 3′ gaps.')
    nt = g.input('neutralize_tn5', 'Nextera XT NT buffer in the cited method',
                 MaterialKind.CONDITION, source=NEXT_SOURCE, inferred=True)
    stripped = g.product('rna_stripped', 'Tagged cDNA after the cited Tn5 neutralization',
                         MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    g.react('strip', 'Strip Tn5 from the transferred ends', StepKind.DEPROTEINIZATION,
            ((tagged, InputRole.TEMPLATE), (nt, InputRole.CONDITION)), (stripped,), source=NEXT_SOURCE)
    rna_f = g.input('rna_f', RNA_F.name, MaterialKind.OLIGO, state=RNA_F, source=NEXT_SOURCE, inferred=True)
    rna_r = g.input('rna_r', RNA_R.name, MaterialKind.OLIGO, state=RNA_R, source=NEXT_SOURCE, inferred=True)
    rna_pol = g.input('rna_pol', 'Nextera XT PCR polymerase from the cited workflow', MaterialKind.CATALYST)
    core = Construct((*s5, retained_insert, *complement_segments(s7)), name="Inferred gap-filled cDNA")
    fill_state = duplex(core.segments, core.name)
    filled = g.product('rna_filled', core.name, MaterialKind.MOLECULAR, state=fill_state,
                       chemical_state=core, inferred=True)
    g.react('rna_fill', 'Fill recessed mosaic-end junctions in the indexing PCR mixture',
            StepKind.EXTENSION, ((stripped, InputRole.TEMPLATE), (rna_f, InputRole.STRUCTURAL),
                                 (rna_r, InputRole.STRUCTURAL), (rna_pol, InputRole.CATALYST)),
            (filled,), source=NEXT_SOURCE)
    rna = Construct((*RNA_F.segments[:-1], *core, *complement_segments(RNA_R.segments[:-1])),
                    name='Inferred scMT transcriptome library')
    rna_pcr_product = g.product('rna_pcr_product', 'Amplified Nextera RNA library',
                                MaterialKind.MOLECULAR, state=duplex(rna.segments, rna.name),
                                chemical_state=rna, inferred=True)
    g.react('rna_pcr', 'Amplify cDNA and add P5/P7 with the inferred Nextera primers', StepKind.PCR,
            ((filled, InputRole.TEMPLATE), (rna_f, InputRole.STRUCTURAL),
             (rna_r, InputRole.STRUCTURAL), (rna_pol, InputRole.CATALYST)), (rna_pcr_product,),
            source=NEXT_SOURCE, geometry=StrandPCRGeometry(
                filled.state,
                (PCRStrandContact('bottom', rna_f.id, RNA_F, len(nx.S5)),
                 PCRStrandContact('top', rna_r.id, RNA_R, len(nx.S7))),
                'The inferred Nextera XT primers pair to the carried S5/S7 arms. '
                'The study PCR cycle count and index members remain open.'))
    beads = g.input('rna_clean_beads', 'AMPure recovery in the cited workflow',
                    MaterialKind.SELECTION, source=NEXT_SOURCE, inferred=True)
    clean_rna_library = g.product('rna_clean_library', 'Recovered Nextera cDNA library',
                                  MaterialKind.LIBRARY, state=rna_pcr_product.state,
                                  chemical_state=rna, inferred=True)
    rna_clean_waste = g.product('rna_clean_waste', 'Excluded Nextera PCR purification fractions',
                                MaterialKind.WASTE, inferred=True)
    g.react('rna_recover', 'Recover the indexed cDNA library before Bioanalyzer assessment',
            StepKind.CLEANUP, ((rna_pcr_product, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (clean_rna_library, rna_clean_waste), source=NEXT_SOURCE)
    g.discard(rna_clean_waste, 'Nonretained material in the cited PCR purification.')
    g.declare_reviewed_scope((nt.id, stripped.id, 'strip', 'rna_fill', filled.id,
                              beads.id, 'rna_recover', clean_rna_library.id), NEXT_SOURCE)
    bioanalyzer = g.input('rna_bioanalyzer', 'Agilent Bioanalyzer 2100', MaterialKind.CONDITION)
    rna_qc = g.product('rna_qc', 'RNA library material used for quality assessment',
                       MaterialKind.QC, state=clean_rna_library.state)
    rna_library = g.product('rna_library', rna.name, MaterialKind.LIBRARY, state=clean_rna_library.state, chemical_state=rna, inferred=True)
    g.react('rna_library_qc', 'Assess the RNA library with the Bioanalyzer',
            StepKind.SAMPLING,
            ((clean_rna_library, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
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
    adapters = g.input('adapters', 'Inferred methylated Guo Table 1 universal and indexed adapters',
                       MaterialKind.ADAPTER, state=rrbs_adapter_scene(), inferred=True, source=RRBS_SOURCE + "; Nucleus-6 SRR3309845 read-through.")
    ligase = g.input('ligase', 'T4 DNA ligase in the cited scRRBS procedure',
                     MaterialKind.CATALYST, source=RRBS_SOURCE)
    joined = Scene()
    for identity in DNA_IDENTITIES:
        insert, _ = prepared.state.strands[identity + ' top'].segs
        joined.strand(identity, rrbs_product(insert), label='Inferred retained strand after both adapter joins')
        joined.junction(identity, RRBS_UNIVERSAL[-1].name, insert.name, 'Universal adapter ligation')
        joined.junction(identity, RRBS_TAIL.name, RRBS_INDEXED[0].name, 'Indexed adapter ligation')
    ligated = g.product('ligated', 'Adapter-ligated genomic and lambda fragments',
                        MaterialKind.MOLECULAR, state=joined, inferred=True)
    donor, = adapters.state.overhangs
    recipient_ends = tuple(end for end in prepared.state.overhangs if end.strand.endswith(' top'))
    ligation_geometry = AdapterLigationGeometry.known(
        'cohesive', prepared.state, adapters.state,
        statement='Both cited options support a common dT/dA contact. The drawing '
                  'follows the explicitly methylated Table 1 oligos. Study stock remains open.',
        contact_pairs=tuple((donor, end) for end in recipient_ends))
    g.react('ligate', 'Ligate the inferred protected scRRBS adapters', StepKind.LIGATION,
            ((prepared, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,), source=RRBS_SOURCE,
            geometry=ligation_geometry)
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
    dna_f = g.input('dna_f', 'Inferred QP1 PCR primer', MaterialKind.OLIGO,
                    state=QP1, source=RRBS_SOURCE, inferred=True)
    dna_r = g.input('dna_r', 'Inferred QP2 PCR primer', MaterialKind.OLIGO,
                    state=QP2, source=RRBS_SOURCE, inferred=True)
    dna_pol = g.input('dna_pol', 'First-round methylome PCR polymerase (not named by Hu et al.)',
                      MaterialKind.CATALYST)
    first, second = rrbs_copies()
    round1_state = duplex(DNA.segments, "Inferred first-round ordinary DNA duplex")
    round1_state.strand("possible carried originals", [role("Possible original converted strands")])
    round1 = g.product('round1', 'First-round methylome amplicons',
                       MaterialKind.MOLECULAR, state=round1_state, chemical_state=DNA, inferred=True)
    first_cycles = g.input('first_cycles', '20 cycles in the first methylome PCR',
                           MaterialKind.CONDITION, source=SOURCE)
    g.react('dna_pcr1', 'Copy converted DNA and retain the inferred adapter arms', StepKind.PCR,
            ((recovered, InputRole.TEMPLATE), (dna_f, InputRole.STRUCTURAL),
             (dna_r, InputRole.STRUCTURAL), (dna_pol, InputRole.CATALYST),
             (first_cycles, InputRole.CONDITION)), (round1,), source=RRBS_SOURCE,
            geometry=StrandPCRGeometry(
                recovered.state, (PCRStrandContact(DNA_IDENTITIES[0] + ' 1', dna_r.id, QP2, len(QP2)),),
                'QP2 initially copies the protected indexed arm. QP1 can use the daughter. '
                'Insert U gives T/A in the amplified DNA.'))
    second_pol = g.input('second_pol', 'Second-round methylome PCR polymerase (not named by Hu et al.)',
                         MaterialKind.CATALYST)
    g.declare_reviewed_scope((second_pol.id,),
        'scMT-seq Methods and cited Guo et al. 2015 Steps 24–31, separate PCR rounds.')
    round2_state = duplex(DNA.segments, "Inferred second-round DNA duplex")
    round2 = g.product('round2', 'Second-round methylome amplicons',
                       MaterialKind.MOLECULAR, state=round2_state, chemical_state=DNA, inferred=True)
    second_cycles = g.input('second_cycles', '12 cycles in the second methylome PCR',
                            MaterialKind.CONDITION, source=SOURCE)
    g.declare_reviewed_scope((first_cycles.id, second_cycles.id), SOURCE)
    g.react('dna_pcr2', 'Reamplify the first-round methylome DNA', StepKind.PCR,
            ((round1, InputRole.TEMPLATE), (dna_f, InputRole.STRUCTURAL),
             (dna_r, InputRole.STRUCTURAL), (second_pol, InputRole.CATALYST),
             (second_cycles, InputRole.CONDITION)), (round2,), source=RRBS_SOURCE,
            geometry=StrandPCRGeometry(
                round1.state, (
                    PCRStrandContact('bottom', dna_f.id, QP1, len(QP1)),
                    PCRStrandContact('top', dna_r.id, QP2, len(QP2)),
                ), "Both published primers for the cited Guo second round pair on the "
                   "inferred duplex. Inter-round study handling remains open.",
            ))
    g.annotate(DetailView(round1.id, "Inferred methylome PCR copies", first.statement, state=first.rows()))
    g.annotate(DetailView(round1.id, "Reciprocal methylome PCR copy", second.statement, state=second.rows()))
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
    dna_library = g.product('dna_library', DNA.name, MaterialKind.LIBRARY, state=selected.state,
                            chemical_state=DNA, inferred=True)
    residue = g.product('page_recovery_residue', 'Material excluded during post-PAGE purification',
                        MaterialKind.WASTE)
    g.react('purify_page_fraction', 'Purify DNA from the selected PAGE interval', StepKind.CLEANUP,
            ((selected, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)), (dna_library, residue),
            changes_molecule=False)
    g.discard(residue, 'Excluded from the recovered library; composition unspecified.')
    rna_source = "Hu et al. published Methods, Single-cell RNA-seq, PMC4858893 line 215"
    rna_submission = g.product('submitted_cytosol_library', 'Cytosolic library retained for sequencing',
                               MaterialKind.LIBRARY, state=rna_library.state)
    g.react('submit_cytosol_library', 'Submit the recovered cytosolic library',
            StepKind.GENERIC, ((rna_library, InputRole.TEMPLATE),), (rna_submission,),
            changes_molecule=False, source=rna_source)
    g.declare_reviewed_scope(('submit_cytosol_library', rna_submission.id), rna_source)
    g.sequence(rna_submission, SequencingPlan(
        library=rna, primers=RNA_PRIMERS, acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'}, unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
        deposited_reads=(RNA_ARCHIVE,),
        limitation='The Picelli Nextera XT model gives compatible physical read and index contacts. '
                   'Cytosol-6 is deposited as single-end HiSeq 2000. Index acquisition, loaded primer '
                   'and instrument cycles remain open.',
    ))
    dna_source = "Hu et al. published Methods, Single-nucleus RRBS, PMC4858893 line 219"
    instrument = g.input('rrbs_acquisition', 'Nuclear RRBS method reports HiSeq 2500',
                         MaterialKind.CONDITION, source=dna_source)
    dna_submission = g.product('submitted_nuclear_library', 'Nuclear RRBS library presented for sequencing',
                               MaterialKind.LIBRARY, state=dna_library.state)
    g.react('submit_nuclear_library', 'Present the recovered nuclear RRBS fraction for sequencing',
            StepKind.GENERIC, ((dna_library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (dna_submission,), changes_molecule=False, source=dna_source)
    g.declare_reviewed_scope((instrument.id, 'submit_nuclear_library', dna_submission.id), dna_source)
    g.sequence(dna_submission, SequencingPlan(
        library=DNA, primers=DNA_PRIMERS, acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'}, unassigned_roles=('Index 1 (i7)',),
        deposited_reads=(DNA_ARCHIVE,),
        limitation='The illustrated methylated adapter option comes from Guo Table 1. Nucleus-6 is '
                   'deposited as single-end HiSeq 2000; Hu Methods name HiSeq 2500. The sample '
                   'adapter stock, acquired index and instrument cycles remain open. Read-through supports '
                   'the Index 3-compatible TTAGGC interval and the full P7-facing sequence.',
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
        'dna_pcr1','round1','dna_pcr2','round2','page','page_select','page_recovery','purify_page_fraction','dna_library'), SOURCE)
    return g.require_publishable()
