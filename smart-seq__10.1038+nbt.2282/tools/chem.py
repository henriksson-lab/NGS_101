"""Protocol-owned molecular declarations; source scope is deliberately bounded."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from illumina import P5, P7
import seqprimers as sp
import nextera as nx
TITLE = 'SMART-seq — original Tn5 branch'
NOTES = '01_smart-seq.html'
SOURCE = 'Ramskold et al. 2012, doi:10.1038/nbt.2282, PMC3467340 Methods and published Supplementary Table 1.'
SUMMARY = ("The walkthrough starts with oligo(dT)-primed first-strand cDNA. Template "
           "switching adds the opposite amplification handle before the modified "
           "Epicentre Nextera preparation. The selected human UHR sample was sequenced "
           "on GAIIx with one 50-base read. Run-primer landing and native index acquisition "
           "remain unassigned.")
CAVEAT = "Native unassigned oligos and adapter geometry remain role tokens; a later protocol's sequence does not establish the original reagent."
SEQ_PRIMERS = ()
ACQUIRED_ROLES = ()
SEQUENCING_UNAVAILABLE = "Native sequencing primer and index assignments remain unverified in this bounded source pass."
SEQUENCING_INTRO = ""
SEQUENCING_ENDING = "Illumina-compatible native cDNA library. Exact native sequencing geometry remains unassigned."
READ_SPECS = (sp.read_spec(
    'Read 1', 50, 'Selected human UHR 1 ng library, GSM967572, sequenced single-end on GAIIx. '
    'The published supplement also lists other libraries sequenced on MiSeq.', 'include'),)
FINAL_CAPTION = "Source-qualified endpoint; unknown ends do not imply canonical Nextera index architecture."
CDS_HANDLE = 'AAGCAGTGGTATCAACGCAGAGTAC'
DT = (Segment('CDS handle', CDS_HANDLE), Segment('CDS dT30', 'T' * 30),
      Segment('CDS VN anchor', 'VN', placeholder=True, bottom='BN'))
DT_SEQUENCE = ''.join(part.top for part in DT)
# PT5163-1 documents the directly related commercial follow-on. The study
# predates the kit, so its revealed bases are a source-qualified inference.
TSO_HANDLE = 'AAGCAGTGGTATCAACGCAGAGTAC'
IS_PRIMER = TSO_HANDLE[:-2]
TSO=(Segment('SMARTer II A handle', TSO_HANDLE, inferred=True),
     Segment('Undisclosed TSO terminus', 'XXXXX', placeholder=True))
COPIED_TSO=tuple(complement_segments(TSO))
PREAMP_PRIMERS=Construct((Segment('IS PCR primer', IS_PRIMER, inferred=True),))
FINAL_LIBRARY=Construct((role('native Epicentre Nextera left end'),role('cDNA fragment'),role('native Epicentre Nextera opposite end')),name='original SMART-seq Tn5 library')
def oligos(): return ('CDS primer — 5′-'+DT_SEQUENCE+'-3′','SMARTer II A handle and IS PCR primer follow the cited commercial manual; exact precommercial stock and undisclosed TSO terminus remain unassigned.')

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
        first_copy.product("Representative paired handles"), PCRPrimer("IS primer", IS_PRIMER),
        statement="The opposite IS site becomes available only after the founding copy.")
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
            (amp,residual_rna), geometry=PCRGeometry.unavailable(
                founder.state, reason='The defining Methods identify the anchor for founding second-strand '
                'synthesis. The CDS-derived site on its daughter is tracked here. Exact precommercial '
                'primer order and complete occupied sites remain unresolved.', symmetric_species=True))
    g.annotate(DetailView('preamp_founder', 'INFERRED — IS primer extension on the commercial reference',
                          first_copy.statement, state=first_copy.rows()))
    g.annotate(DetailView('preamp', 'INFERRED — inward sites after the first copy',
                          later_sites.statement, state=later_sites.rows()))
    g.mark_terminal(Terminal(residual_rna.id,Disposition.UNRESOLVED,'RNA is not converted into cDNA or physically discarded by PCR. Native thermal fate and carryover through subsequent bead cleanups remain unassigned.'))
    aliquot = g.product('tagmentation_input', 'Approximately 5 ng of amplified cDNA',
                        M.MOLECULAR, state=amp.state)
    reserve = g.product('amplified_cdna_reserve', 'Amplified cDNA outside the selected input, if any',
                         M.MOLECULAR, state=amp.state)
    g.react('allocate_tagmentation', 'Allocate approximately 5 ng of amplified cDNA',
            K.SPLIT, ((amp, I.TEMPLATE),), (aliquot, reserve))
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             'The paper does not assign remaining cDNA amount or use.'))
    tn=g.input('transposome','Original Epicentre Nextera transposase and 5x HMW buffer; native oligos unassigned',M.ADAPTER)
    tn_enzyme=g.input('tn_enzyme','native Tn5 transposase',M.CATALYST)
    tagged_state=single('native tagged-fragment population',(role('native transferred adapter boundary'),role('cDNA fragment'),role('native opposite fragment end')))
    tagged=g.product('tagged','native tagmented cDNA populations',M.MOLECULAR,state=tagged_state)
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
    epicentre_reference = 'Contemporaneous Epicentre Nextera Lit307 manual, pp. 2 and 7, reference for standard PCR'
    ip = g.input('index_primers', 'Nextera Primer Cocktail from the historical reference',
                 M.MOLECULAR, inferred=True, source=epicentre_reference)
    component_specs = (
        ('epicentre_primer1', 'Epicentre Primer 1', P5[:20]),
        ('epicentre_primer2', 'Epicentre Primer 2', P7[:21]),
        ('epicentre_adaptor1', 'Epicentre Adaptor 1', P5 + 'GCCTCCCTCGCGCCATCAG'),
    )
    primer_components = tuple(
        g.product(key, label, M.OLIGO, state=Construct([Segment(label, sequence, inferred=True)]),
                  inferred=True, source=epicentre_reference)
        for key, label, sequence in component_specs
    )
    g.react('index_cocktail_components', 'INFERRED — view components of the same Primer Cocktail',
            K.GENERIC, ((ip, I.STRUCTURAL),), primer_components, changes_molecule=False,
            source=epicentre_reference)
    ip_reverse = g.input('index_reverse', 'Separate Adaptor 2 contribution; barcode choice open',
                         M.OLIGO, inferred=True, source=epicentre_reference)
    ipol = g.input('index_polymerase', 'Nextera PCR enzyme', M.CATALYST,
                   inferred=True, source=epicentre_reference)
    buffer = g.input('index_buffer', 'Nextera PCR buffer', M.CONDITION,
                     inferred=True, source=epicentre_reference)
    pcr_input = g.product('initially_extended', 'Reference initial extension on purified tagged DNA',
                          M.MOLECULAR, state=released.state, inferred=True, source=epicentre_reference)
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
    _, retained_fragment, _ = pcr_input.state.strands['molecule'].segs
    left_end, _, right_end = FINAL_LIBRARY.segments
    endpoint = Construct((left_end, retained_fragment, right_end), name=FINAL_LIBRARY.name)
    lib = g.product('indexed', 'indexed cDNA library', M.LIBRARY, state=endpoint)
    g.react('index_pcr', 'Nine cycles of original standard Nextera PCR', K.PCR,
            ((pcr_input, I.TEMPLATE), *carried_reagents), (lib,),
            geometry=PCRGeometry.unavailable(
                pcr_input.state, reason='The historical guide identifies the reference primer stock. '
                'Study-specific adapter choice and primer contacts remain unvalidated.'))
    g.sequence(lib, SequencingPlan(
        library=lib.state, acquired_roles=("Read 1",), read_lengths={"Read 1": 50},
        read_uses={"Read 1": "include"},
        limitation="Supplementary Table 1 lists 50-base single-end GAIIx reads for "
                   "the tagmented human UHR 1 ng sample HCT21007. GEO links GSM967572 to "
                   "SRX160284 and NCBI RunInfo reports one run, SRR522145, with SINGLE "
                   "layout and a 50-base mean. " + SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()

REVIEWED=('rna', 'dt', 'rt', 'first', 'reverse_transcription', 'tso', 'switched', 'template_switch', 'preamp_primers', 'preamp_polymerase', 'amplified', 'residual_rna', 'preamp', 'allocate_tagmentation', 'transposome', 'tn_enzyme', 'tagged', 'tagment', 'strip_pb', 'strip_transposase', 'index_primers', 'index_cocktail_components', 'index_reverse', 'index_polymerase', 'index_buffer', 'initially_extended', 'index_initial_extension', 'indexed', 'index_pcr', 'strip_cleanup', 'strip_cleanup_recovered', 'strip_cleanup_waste', 'strip_cleanup_selection')
