"""Protocol-owned molecular declarations; source scope is deliberately bounded."""
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
TITLE = 'SMART-seq — original Tn5 branch'
NOTES = '01_smart-seq.html'
SOURCE = 'Ramskold et al. 2012, doi:10.1038/nbt.2282, PMC3467340 Methods and published Supplementary Table 1.'
SUMMARY = ("The walkthrough starts with oligo(dT)-primed first-strand cDNA. Template "
           "switching adds the opposite amplification handle before the modified "
           "Epicentre Nextera preparation. The selected human UHR sample was sequenced "
           "on GAIIx with one 50-base read; no index read is reported.")
CAVEAT = ("The original experiment predates the commercial SMARTer kit. "
          "The displayed library arms and primer contacts are inferred from the "
          "contemporaneous Epicentre Nextera workflow used for standard PCR.")
EPICENTRE_REFERENCE = "Epicentre Nextera DNA Sample Prep Kit (Illumina-compatible), Lit307, pp. 2–4 and 7–8."
ME = "AGATGTGTATAAGAGACAG"
EPICENTRE_R1 = "GCCTCCCTCGCGCCATCAG" + ME
EPICENTRE_R2 = "GCCTTGCCAGCCCGCTCAG" + ME
PRIMER_1 = "AATGATACGGCGACCACCGA"
PRIMER_2 = "CAAGCAGAAGACGGCATACGA"
ADAPTOR_1 = "AATGATACGGCGACCACCGAGATCTACACGCCTCCCTCGCGCCATCAG"
ADAPTOR_2 = "CAAGCAGAAGACGGCATACGAGATCGGTCTGCCTTGCCAGCCCGCTCAG"
SEQ_PRIMERS = (sp.SeqPrimer("Read 1", "Candidate original Epicentre Read 1", EPICENTRE_R1),)
SEQUENCING_UNAVAILABLE = (
    "The captured product follows the unbarcoded Lit307 example. An optional single barcode "
    "lies inside the opposite arm. Supplementary Table 1 lists the selected sample by "
    "GAIIx lane (s_7) and reports no sample barcode or index read, so the unbarcoded "
    "Lit307 Adaptor 2 is shown."
)
FINAL_CAPTION = "INFERRED — Epicentre Lit307 unbarcoded reference for the original SMART-seq Tn5 branch."
CDS_HANDLE = 'AAGCAGTGGTATCAACGCAGAGTAC'
DT = (Segment('CDS handle', CDS_HANDLE), Segment('CDS dT30', 'T' * 30),
      Segment('CDS VN anchor', 'VN', placeholder=True, bottom='BN'))
DT_SEQUENCE = ''.join(part.top for part in DT)
# PT5163-1 documents the directly related commercial follow-on. The study
# predates the kit, so its revealed bases are a source-qualified inference.
TSO_HANDLE = 'AAGCAGTGGTATCAACGCAGAGTAC'
IS_PRIMER = TSO_HANDLE[:-2]
TSO=(Segment('SMARTer II A handle', TSO_HANDLE, inferred=True),
     Segment('SMARTer II A 3′ end (Clontech-undisclosed)', 'XXXXX', placeholder=True))
COPIED_TSO=tuple(complement_segments(TSO))
PREAMP_PRIMERS=Construct((Segment('IS PCR primer', IS_PRIMER, inferred=True),))
def oligos():
    return (
        'CDS primer — 5′-' + DT_SEQUENCE + '-3′',
        'SMARTer II A handle and IS PCR primer follow the cited Clontech manual PT5163-1 '
        '(Boxes 1–2). Clontech prints the last five SMARTer II A bases as XXXXX '
        '("undisclosed base in the proprietary SMARTer oligo sequence"); the study names '
        'the oligo but prints no sequence of its precommercial stock.',
        *(f'Epicentre {label} — 5′-{sequence}-3′' for label, sequence in (
            ("Primer 1", PRIMER_1), ("Primer 2", PRIMER_2), ("Adaptor 1", ADAPTOR_1),
            ("Adaptor 2 (unbarcoded reference)", ADAPTOR_2), ("Read 1 Primer", EPICENTRE_R1),
        )),
    )


def tagged_fragment():
    # The vendor schematic shows a staggered unlike-ended fragment.
    # This view leaves the widths and occupancy of the staggered ends open.
    core = Segment("cDNA fragment interior", "N" * 16, placeholder=True)
    opposite_core, = complement_segments((core,))
    scene = Scene()
    scene.strand("read_1_transfer", (
        Segment("Transferred Read 1 arm", EPICENTRE_R1, "r1", inferred=True),
        role("left cDNA edge"), core,
    ), label="INFERRED — Read 1 transfer")
    scene.anneal("read_2_transfer", (
        Segment("Transferred Read 2 arm", EPICENTRE_R2, "r2", inferred=True),
        role("right cDNA edge"), opposite_core,
    ), to="read_1_transfer", pair=(opposite_core.name, core.name),
                 label="INFERRED — Read 2 transfer")
    return scene


def epicentre_extension(tagged):
    left_arm, left_edge, core = tagged.strands["read_1_transfer"].segs
    right_arm, right_edge, _ = tagged.strands["read_2_transfer"].segs
    return Construct((
        left_arm, left_edge, core, complement_segments((right_edge,))[0],
        Segment("Copied Read 2 arm", revcomp(right_arm.top), "r2", inferred=True),
    ), name="Inferred filled Epicentre fragment")


def epicentre_amplicon(filled):
    forward, *insert, reverse = filled
    left_site = forward.top.removesuffix(ME)
    right_site = revcomp(reverse.top).removesuffix(ME)
    if not (ADAPTOR_1.endswith(left_site) and ADAPTOR_2.endswith(right_site)):
        raise ValueError("Epicentre adaptor primer suffixes must match the filled fragment")
    return Construct((
        Segment("Adaptor 1 cluster tail", ADAPTOR_1[:-len(left_site)], "p5", inferred=True),
        forward, *insert, reverse,
        Segment("Copied Adaptor 2 cluster tail",
                revcomp(ADAPTOR_2[:-len(right_site)]), "p7", inferred=True),
    ), name="Inferred original SMART-seq Epicentre library")


def single(label, parts):
    return molecule(label, tuple(parts))
def duplex(label, parts):
    return Scene.duplex(parts,unpaired=tuple(p.name+"'" for p in parts if p.is_role_token()))
def cleanup(g, current, ident, label):
    out=g.product(ident+'_recovered',label,M.MOLECULAR,state=current.state)
    waste=g.product(ident+'_waste','removed supernatant and washes',M.WASTE)
    reagent=g.input(ident+'_selection',label,M.SELECTION)
    g.react(ident,label,K.CLEANUP,((current,I.TEMPLATE),(reagent,I.SELECTION)),(out,waste),changes_molecule=False)
    g.discard(waste,'Physically removed during the stated purification')
    return out

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    rna=g.input('rna','Poly(A) RNA in the selected 1 ng human reference RNA input',M.MOLECULAR,state=single('RNA',(role('RNA transcript'),role('native poly(A) tract'))),primary=True)
    dt=g.input('dt','Source CDS anchored oligo(dT)30VN',M.OLIGO,state=Construct(DT))
    rt=g.input('rt','MMLV-derived SMARTScribe reverse transcriptase',M.CATALYST)
    first=g.product('first','first-strand cDNA',M.MOLECULAR,state=single('first cDNA',(*DT,role('reverse-transcribed RNA'),role('native untemplated cDNA 3-prime boundary'))))
    first.state.strand('retained_RNA',(role('independent source RNA template'),),label='RNA retained after RT; extent and hybrid geometry unassigned')
    g.react('reverse_transcription','Reverse-transcribe poly(A) RNA using the printed CDS primer',K.REVERSE_TRANSCRIPTION,((rna,I.TEMPLATE),(dt,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
    tso=g.input('tso','Study template-switch reagent with commercial SMARTer II A sequence reference',M.OLIGO,state=Construct(TSO))
    switched_state=single('template-switched single strand',(*DT,role('reverse-transcribed RNA'),*COPIED_TSO))
    switched_state.strand('retained_RNA', first.state.strands['retained_RNA'].segs,
                          label='RNA carried from first-strand synthesis; hybrid occupancy unassigned')
    switched=g.product('switched','single-stranded template-switched cDNA',M.MOLECULAR,state=switched_state)
    g.react('template_switch','Copy the native template-switch oligo in the same RT',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
    primers=g.input('preamp_primers','Study PCR primer with commercial IS sequence reference',M.OLIGO,state=PREAMP_PRIMERS)
    pol=g.input('preamp_polymerase','Native kit cDNA amplification polymerase',M.CATALYST)
    tracked_cds_side = Construct(switched.state.strands['molecule'].segs).slice(
        'CDS handle', 'reverse-transcribed RNA')
    amp=g.product('amplified','amplified full-length double-stranded cDNA',M.MOLECULAR,
                  state=duplex('amplified', (*tracked_cds_side, role('native SMARTer-derived end'))))
    residual_rna=g.product('residual_rna','RNA-template-derived material after PCR thermal cycling',M.MOLECULAR,state=single('RNA-derived population',(role('native RNA and thermal breakdown products; proportions unassigned'),)))
    conditional_strand = Construct(switched.state.strands['molecule'].segs,
                                    name="Study switched strand with follow-on kit sequence reference")
    first_copy = PrimerExtension(conditional_strand, PREAMP_PRIMERS, len(IS_PRIMER),
                                 "Use the tracked CDS-origin strand and a conditional commercial TSO-end reference.")
    later_sites = PCRGeometry.symmetric(
        first_copy.product("Representative paired handles"),
        PCRPrimer("IS PCR primer", IS_PRIMER, anneal_nt=len(IS_PRIMER), inferred=True),
        statement="INFERRED from Clontech PT5163-1: the IS PCR primer anneals at both "
                  "copied handles once the founding copy exists. The defining Methods name "
                  "the kit IS PCR reagent; the precommercial stock sequence is not printed.")
    founder_view = Scene()
    founder_view.strand('original cDNA', switched.state.strands['molecule'].segs,
                        label='Retained template-switched cDNA')
    founder_view.strand('copied CDS-side window', complement_segments(tracked_cds_side.segments),
                        label='INFERRED — CDS handle on the founding complementary strand')
    founder_view.strand('retained RNA', switched.state.strands['retained_RNA'].segs,
                        label='RNA-derived material in the same well')
    founder = g.product('preamp_first_copy', 'Founding copy plus the original cDNA and RNA-derived material',
                        M.MOLECULAR, state=founder_view, inferred=True)
    carried = g.product('preamp_primer_carried', 'Same amplification primer stock after the founding copy',
                        M.OLIGO, state=primers.state)
    catalyst = g.product('preamp_polymerase_carried', 'Same polymerase after the founding copy', M.CATALYST)
    g.react('preamp_founder', 'INFERRED — copy from the anchor on the first cDNA',
            K.EXTENSION, ((switched,I.TEMPLATE),(primers,I.STRUCTURAL),(pol,I.CATALYST)),
            (founder, carried, catalyst), source=SOURCE)
    g.declare_reviewed_scope(('preamp_founder',), SOURCE)
    g.react('preamp', 'PCR preamplification: 12 cycles for the selected 1 ng human reference RNA',
            K.PCR, ((founder,I.TEMPLATE),(carried,I.STRUCTURAL),(catalyst,I.CATALYST)),
            (amp,residual_rna), geometry=later_sites)
    g.annotate(DetailView('preamp_founder', 'INFERRED — IS primer extension on the commercial reference',
                          first_copy.statement, state=first_copy.rows()))
    g.mark_terminal(Terminal(residual_rna.id,Disposition.UNRESOLVED,'RNA is not converted into cDNA or physically discarded by PCR. Native thermal fate and carryover through subsequent bead cleanups remain unassigned.'))
    aliquot = g.product('tagmentation_input', 'Approximately 5 ng of amplified cDNA',
                        M.MOLECULAR, state=amp.state)
    reserve = g.product('amplified_cdna_reserve', 'Amplified cDNA outside the selected input, if any',
                         M.MOLECULAR, state=amp.state)
    g.react('allocate_tagmentation', 'Allocate approximately 5 ng of amplified cDNA',
            K.SPLIT, ((amp, I.TEMPLATE),), (aliquot, reserve))
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'The paper does not assign remaining cDNA amount or use.'))
    tn=g.input('transposome','Original Epicentre Nextera transposase and 5x HMW buffer',M.ADAPTER)
    tn_enzyme=g.input('tn_enzyme','native Tn5 transposase',M.CATALYST)
    tagged_state = tagged_fragment()
    tagged=g.product('tagged','native tagmented cDNA populations',M.MOLECULAR,state=tagged_state, source=EPICENTRE_REFERENCE, inferred=True)
    tagged_state.strand('other tagged populations', (role('other end combinations and terminal fragments'),),
                        label='Co-present products before SPRI purification')
    g.react('tagment','Tagment approximately 5 ng cDNA: 55 °C for 5 min',K.TAGMENTATION,
            ((aliquot,I.TEMPLATE),(tn,I.STRUCTURAL),(tn_enzyme,I.CATALYST)),(tagged,))
    pb = g.input('strip_pb', '35 µL PB to strip transposase from tagged DNA', M.CONDITION)
    stripped = g.product('stripped_dna', 'Tagged DNA mixture after transposase stripping',
                         M.MOLECULAR, state=tagged.state)
    g.react('strip_transposase', 'Strip native Nextera transposase from tagmented DNA',
            K.DEPROTEINIZATION, ((tagged,I.TEMPLATE),(pb,I.CONDITION)), (stripped,))
    released=cleanup(g,stripped,'strip_cleanup','Purify tagged DNA with 88 µL SPRI XP, sample:beads 1:1.6')
    epicentre_reference = EPICENTRE_REFERENCE
    ip = g.input('index_primers', 'Nextera Primer Cocktail from the historical reference',
                 M.MOLECULAR, inferred=True, source=epicentre_reference)
    component_specs = (
        ('epicentre_primer1', 'Epicentre Primer 1', PRIMER_1),
        ('epicentre_primer2', 'Epicentre Primer 2', PRIMER_2),
        ('epicentre_adaptor1', 'Epicentre Adaptor 1', ADAPTOR_1),
    )
    primer_components = tuple(
        g.product(key, label, M.OLIGO, state=Construct([Segment(label, sequence, inferred=True)]),
                  inferred=True, source=epicentre_reference)
        for key, label, sequence in component_specs
    )
    g.react('index_cocktail_components', 'INFERRED — view components of the same Primer Cocktail',
            K.GENERIC, ((ip, I.STRUCTURAL),), primer_components, changes_molecule=False,
            source=epicentre_reference)
    ip_reverse = g.input('index_reverse', 'Adaptor 2, unbarcoded member used in this reference',
                         M.OLIGO, state=Construct([Segment('Epicentre Adaptor 2', ADAPTOR_2, inferred=True)]),
                         inferred=True, source=epicentre_reference)
    ipol = g.input('index_polymerase', 'Nextera PCR enzyme', M.CATALYST,
                   inferred=True, source=epicentre_reference)
    buffer = g.input('index_buffer', 'Nextera PCR buffer', M.CONDITION,
                     inferred=True, source=epicentre_reference)
    pcr_input = g.product('initially_extended', 'Reference initial extension on purified tagged DNA',
                          M.MOLECULAR, state=epicentre_extension(released.state), inferred=True, source=epicentre_reference)
    pcr_reagents = (*((component, I.STRUCTURAL) for component in primer_components),
                    (ip_reverse, I.STRUCTURAL),
                    (ipol, I.CATALYST), (buffer, I.CONDITION))
    carried_reagents = tuple(
        (g.product('carried_' + reagent.id, reagent.label, reagent.kind,
                   state=reagent.state, chemical_state=reagent.chemical_state), role_)
        for reagent, role_ in pcr_reagents
    )
    g.react('index_initial_extension', 'INFERRED — initial extension in the standard Epicentre PCR',
            K.EXTENSION, ((released, I.TEMPLATE), *pcr_reagents),
            (pcr_input, *(reagent for reagent, _ in carried_reagents)), source=epicentre_reference)
    endpoint = epicentre_amplicon(pcr_input.state)
    lib = g.product('indexed', 'Inferred Epicentre cluster-ready library', M.LIBRARY,
                    state=endpoint, inferred=True, source=epicentre_reference)
    g.react('index_pcr', 'Nine cycles of original standard Nextera PCR', K.PCR,
            ((pcr_input, I.TEMPLATE), *carried_reagents), (lib,),
            geometry=PCRGeometry.exact(
                pcr_input.state,
                PCRPrimer('Epicentre Adaptor 1', ADAPTOR_1, anneal_nt=len(EPICENTRE_R1) - len(ME), inferred=True),
                PCRPrimer('Epicentre Adaptor 2', ADAPTOR_2, anneal_nt=len(EPICENTRE_R2) - len(ME), inferred=True),
                statement='INFERRED from Epicentre Lit307: the 3′ ends of Adaptor 1 and Adaptor 2 anneal to '
                          'the transferred Read 1 and Read 2 arms and install the cluster tails; Primer 1 '
                          'and Primer 2 then match the outer ends of that product.'))
    g.sequence(lib, SequencingPlan(
        library=lib.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1",), read_lengths={"Read 1": 50},
        read_uses={"Read 1": "include"},
        limitation="Supplementary Table 1 lists 50-base single-end GAIIx reads for "
                   "the tagmented human UHR 1 ng sample HCT21007. GEO links GSM967572 to "
                   "SRX160284 and NCBI RunInfo reports one run, SRR522145, with SINGLE "
                   "layout and a 50-base mean. " + SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()

REVIEWED=('rna', 'dt', 'rt', 'first', 'reverse_transcription', 'tso', 'switched', 'template_switch', 'preamp_primers', 'preamp_polymerase', 'amplified', 'residual_rna', 'preamp', 'allocate_tagmentation', 'transposome', 'tn_enzyme', 'tagged', 'tagment', 'strip_pb', 'strip_transposase', 'index_primers', 'index_cocktail_components', 'index_reverse', 'index_polymerase', 'index_buffer', 'initially_extended', 'index_initial_extension', 'indexed', 'index_pcr', 'strip_cleanup', 'strip_cleanup_recovered', 'strip_cleanup_waste', 'strip_cleanup_selection')
