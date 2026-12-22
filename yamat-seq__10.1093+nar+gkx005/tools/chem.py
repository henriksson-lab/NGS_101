"""Published YAMAT native chemistry; unknown kit members remain local roles."""
from dataclasses import replace

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Disposition, InputRole as R, MaterialKind as M, ProtocolGraph, SequencingPlan, StepKind as K, Terminal, DetailView
from protocol_model import role
import seqprimers as sp

TITLE='YAMAT-seq — Y-shaped adapter mature-tRNA sequencing'
NOTES='01_yamat_seq.html'
SOURCE='Shigematsu et al., Nucleic Acids Research (2017); <a href="https://doi.org/10.1093/nar/gkx005">doi:10.1093/nar/gkx005</a>, Methods and Results Y-adapter description.'
CAVEAT = ('The Methods order gives Y-3′-AD a terminal /3ddC/. The Results describe a 3′ hydroxyl. '
          'The diagram follows the Methods order. The acceptor-stem contact uses the published '
          'synthetic tRNA-Asp/GUC example. The main library follows an inferred native G-discriminator class.')
TRUSEQ_SOURCE = 'Illumina Adapter Sequences #1000000002694 v00 (October 2015), TruSeq Small RNA, p. 18'
TRUSEQ_URL = 'https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf#page=18'
READ_LENGTHS = {'Read 1': 100}
Y3_SEQUENCE='GTATCCAGTTGGAATTCTCGGGTGCCAAGG'
RTP_REFERENCE = 'G' + revcomp(TRUSEQ_SMALL_RNA_RA3)
Y5_DNA='GTTCAGAGTTCTACAGTCCGACGATCACTGGATACTG'
Y3=Segment('Y-3-prime-AD',Y3_SEQUENCE,note='DNA; source ordered 5P')
DDC=Segment('terminal ddC','C',note='physical additional 3′ dideoxycytidine from /3ddC/')
Y5_C_RNA='GC'
SYNTHETIC_TRNA='UCCUCGUUAGUAUAGUGGUGAGUAUCCCCGCCUGUCACGCGGGAGACCGGGGUUCGAUUCCCCGACGGGGAGCCA'

RP1_FOOTPRINT = TRUSEQ_SMALL_RNA_RA5[:21]
SAMPLE_INDEX = Segment('i7 sample-index family', 'N' * 6, 'cbc', placeholder=True,
                       inferred=True, feature=feature('yamat.vendor_reference_index', 'sample_index', 'fixed'))
RTP = Construct((Segment('TruSeq Small RNA RTP', RTP_REFERENCE, inferred=True),), name='Inferred TruSeq RTP')
RP1 = Construct((Segment('P5', P5, 'p5', inferred=True),
                 Segment('RP1 3′ footprint', RP1_FOOTPRINT, inferred=True)),
                name='Inferred TruSeq Small RNA RP1')
RPI = Construct((Segment('P7', P7, 'p7', inferred=True), SAMPLE_INDEX,
                 Segment('RPI 3′ arm', TRUSEQ_SMALL_RNA_PCR_ARM, 'r2', inferred=True)),
                name='Inferred TruSeq Small RNA RPI family')
READ_PRIMER = sp.custom('Read 1', 'Inferred Y5-adjacent Read 1 footprint', TRUSEQ_SMALL_RNA_RA5,
                        TRUSEQ_SOURCE, 'The compatible footprint directly precedes the reported 13 Y5 bases.')

def oligos():
    return ('Y-3′-AD — 5′-/5Phos/'+Y3_SEQUENCE+'/3ddC/-3′',)+tuple(
        'Y-5′-AD-'+base+' — 5′-'+Y5_DNA+'g'+base.lower()+'-3′ (last two residues RNA)'
        for base in 'AGCU')


def adapter_set_scene():
    sc=Scene()
    for base in 'AGCU':
        sc.strand('y5_'+base,[Segment('Y5 '+base+' DNA',Y5_DNA),
                                Segment('Y5 '+base+' RNA','G'+base,note='RNA')],label='Y-5′-AD-'+base)
    sc.strand('y3',[Y3,DDC],label='Y-3′-AD',mod5='/5Phos/',mod3='/3ddC/')
    return sc


def trna_scene(acylated=False):
    sc=Scene();sc.strand('trna',[role('mature tRNA body, RNA'),role('discriminator N'),
                                Segment('CCA','CCA',note='RNA')],label='mature tRNA',mod5='p',
                         mod3='aminoacyl ester (population includes uncharged RNA)' if acylated else 'OH')
    return sc


def annealed_scene():
    # Methods tests the natural G discriminator with Y5-C. Only the three
    # acceptor pairs nearest the Y adapter are needed to position the nicks.
    full=Y5_DNA+Y5_C_RNA
    candidates=[n for n in range(1,len(Y3_SEQUENCE)+1) if full[:-4].endswith(revcomp(Y3_SEQUENCE[:n]))]
    n=max(candidates)
    sc=Scene()
    sc.strand('y5',[Segment('Y5 DNA arm',full[:-(n+4)]),Segment('Y5 stem',full[-(n+4):-4]),
                     Segment('Y5 overhang DNA',full[-4:-2]),Segment('Y5 overhang RNA',full[-2:],note='RNA')],
              label='Y5-C',mod3='OH')
    sc.anneal('y3',[Segment('Y3 stem',Y3_SEQUENCE[:n]),Segment('Y3 tail',Y3_SEQUENCE[n:]),DDC],to='y5',
               pair=('Y3 stem','Y5 stem'),unpaired=('Y3 tail',DDC.name),mod5='p',mod3='/3ddC/',label='Y3')
    sc.anneal('trna3',[Segment('3′ acceptor arm',SYNTHETIC_TRNA[-7:-4]),
                       Segment('discriminator and CCA',SYNTHETIC_TRNA[-4:])],to='y5',
              pair=('discriminator and CCA','Y5 overhang DNA'),label='tRNA-Asp/GUC 3′ region',mod3='OH')
    sc.anneal('trna5',[Segment('5′ acceptor arm',SYNTHETIC_TRNA[:3])],to='trna3',
              pair=('5′ acceptor arm','3′ acceptor arm'),above=True,label='same tRNA 5′ region',mod5='p')
    for left, right in ((('y5','Y5 overhang RNA'),('trna5','5′ acceptor arm')),
                        (('y3','Y3 stem'),('trna3','discriminator and CCA'))):
        if sc.strands[left[0]].span(left[1])[1] != sc.strands[right[0]].span(right[1])[0]:
            raise ValueError('YAMAT nick must join adjacent ends across the paired stem')
    sc.ligation_end('y5','Y5 overhang RNA',kind='splinted',polarity='3-prime',text='RNA 3′-OH at first nick')
    sc.ligation_end('trna5','5′ acceptor arm',kind='splinted',polarity='5-prime',owner='substrate',text='RNA 5′-P at first nick')
    sc.ligation_end('trna3','discriminator and CCA',kind='splinted',polarity='3-prime',owner='substrate',text='RNA 3′-OH at second nick')
    sc.ligation_end('y3','Y3 stem',kind='splinted',polarity='5-prime',text='DNA 5′-P at second nick')
    return sc


def ligated_scene():
    sc = Scene()
    parts = (
        Segment('Y5 DNA', Y5_DNA), Segment('Y5-C terminal RNA', Y5_C_RNA, inferred=True),
        role('Native mature tRNA body', inferred=True),
        Segment('G discriminator', 'G', inferred=True), Segment('RNA CCA', 'CCA'), Y3, DDC,
    )
    sc.strand('ligated', parts, label='Inferred native G-discriminator tRNA after both seals', mod3='/3ddC/')
    sc.junction('ligated', 'Y5-C terminal RNA', 'Native mature tRNA body', 'Rnl2 ligation')
    sc.junction('ligated', 'RNA CCA', Y3.name, 'Rnl2 ligation')
    return sc


def rtp_contact_scene(template):
    contact = Segment('Y3 RA3-derived tract and ordered ddC', TRUSEQ_SMALL_RNA_RA3 + DDC.top)
    if not Y3_SEQUENCE.endswith(TRUSEQ_SMALL_RNA_RA3):
        raise ValueError('The Y3 oligo must supply the vendor RA3 interval')
    sc = Scene()
    sc.strand('ligated RNA', (*template.segs[:-2],
                            Segment('Y3 stem-proximal sequence', Y3_SEQUENCE[:-len(TRUSEQ_SMALL_RNA_RA3)]),
                            contact), mod3=template.mod3, label='Native tRNA with the two ligated adapters')
    sc.anneal('RTP reference', list(RTP), to='ligated RNA', pair=(RTP.segments[0].name, contact.name),
              label='Inferred RTP contact on the Methods ddC order')
    return sc


def cdna_scene(copy, retained_rna):
    sc = Scene()
    sc.strand('cdna', list(copy), label=copy.name)
    sc.strand('rna', retained_rna.segs, mod3=retained_rna.mod3,
              label='Retained adapter-bearing RNA template')
    sc.note('rna', 'Both earlier Rnl2 seals and the physical terminal ddC remain on this '
                   'representative template. Occupancy of the RNA–cDNA hybrid remains open.')
    return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    t=g.input('trna','total RNA including aminoacylated mature tRNA',M.BIOLOGICAL,state=trna_scene(True),primary=True)
    alk=g.input('alkaline','Tris pH9;37°C40min',M.CONDITION)
    free=g.product('deacylated','deacylated RNA',M.MOLECULAR,state=trna_scene())
    aa=g.product('released_amino_acids','hydrolytically released amino acids',M.MOLECULAR)
    g.react('deacylate','Remove aminoacyl groups',K.CHEMICAL_CONVERSION,((t,R.TEMPLATE),(alk,R.CONDITION)),(free,aa))
    etoh=g.input('ethanol','ethanol precipitation',M.SELECTION)
    recovered=g.product('recovered','ethanol-recovered deacylated RNA',M.MOLECULAR,state=free.state)
    sol=g.product('precipitation_supernatant','discarded precipitation supernatant; released amino acids/reagents',M.WASTE)
    g.react('precipitate','Ethanol precipitation after deacylation',K.CLEANUP,
             ((free,R.TEMPLATE),(aa,R.TEMPLATE),(etoh,R.SELECTION)),(recovered,sol))
    g.discard(sol,'supernatant physically removed during RNA recovery; component-specific recovery not quantified')
    adapter=g.input('adapter','four Y5 DNA/RNA variants plus 5P/3ddC Y3',M.ADAPTER,state=adapter_set_scene())
    anneal=g.input('annealing','90°C2min then37°C15min with annealing buffer',M.CONDITION)
    complex_=g.product('complex','noncovalent Y-adapter/tRNA complex',M.MOLECULAR,state=annealed_scene())
    g.react('anneal','Anneal discriminator-matched Y adapters',K.HYBRIDIZATION,
             ((recovered,R.TEMPLATE),(adapter,R.STRUCTURAL),(anneal,R.CONDITION)),(complex_,))
    ligase=g.input('rnl2','T4 RNA ligase2;37°C1h then4°Covernight',M.CATALYST)
    sealed=g.product('sealed','Y5–tRNA–Y3 covalent strand; native modifications retained',M.MOLECULAR,state=ligated_scene())
    g.react('seal','Seal both RNA/RNA and RNA/DNA nicks',K.NICK_SEALING,
             ((complex_,R.TEMPLATE),(ligase,R.CATALYST)),(sealed,),
             geometry=AdapterLigationGeometry.known('splinted',complex_.state,
              statement='Figure 1 and Results place the Y5 3′-OH/tRNA 5′-P and tRNA 3′-OH/Y3 5′-P nicks on opposite sides of the paired Y adapter and acceptor stem. The regional sequence uses the published synthetic tRNA-Asp/GUC and Y5-C pair.'))
    rt_aliquot=g.product('rt_aliquot','6 µL aliquot of the ligated RNA preparation',
                         M.MOLECULAR,state=sealed.state)
    ligation_remainder=g.product('ligation_remainder','Untransferred ligation mixture',
                                  M.MOLECULAR,state=sealed.state)
    g.react('allocate_rt','Withdraw the ligated RNA aliquot for reverse transcription',K.SPLIT,
             ((sealed,R.TEMPLATE),),(rt_aliquot,ligation_remainder),changes_molecule=False)
    g.mark_terminal(Terminal(ligation_remainder.id,Disposition.UNRESOLVED,
                             'Subsequent use of the untransferred mixture is unassigned.'))
    native_rna = rt_aliquot.state.strands['ligated']
    rtp = g.input('rtp', 'Inferred TruSeq Small RNA RTP', M.OLIGO,
                  state=RTP, inferred=True, source=TRUSEQ_SOURCE)
    anneal_rtp = g.input('rtp_annealing_condition', '70 °C for 2 minutes, then cool on ice', M.CONDITION)
    primed = g.product('rtp_primed_rna', 'Ligated tRNA and annealed RTP in the RT preparation',
                       M.MOLECULAR, state=rtp_contact_scene(native_rna), inferred=True)
    carried_rtp = g.product('carried_rtp', 'RTP already added to the ligated RNA aliquot',
                            M.OLIGO, state=rtp.state, inferred=True)
    g.react('anneal_rtp', 'Anneal RTP to the Y3 adapter before adding the RT mix', K.HYBRIDIZATION,
            ((rt_aliquot,R.TEMPLATE),(rtp,R.STRUCTURAL),(anneal_rtp,R.CONDITION)), (primed,carried_rtp))
    template = Construct((replace(part, top=part.top.replace('U', 'T')) if not part.is_role_token() else part
                          for part in native_rna.segs), name='Ligated mature tRNA in DNA notation')
    rt_copy = PrimerExtension(template, RTP, len(RTP),
                             'RTP includes the G complementary to the ordered ddC. The productive '
                             'copy extends through the tRNA and into Y5.', template_mod3=native_rna.mod3)
    first_strand = rt_copy.product('Inferred first strand extending through the Y5 adapter')
    rt = g.input('ssiii', 'SuperScript III in the added reverse-transcription mix', M.CATALYST)
    dntps = g.input('rt_dntps', 'dNTP component of the same reverse-transcription mix', M.MOLECULAR)
    first = g.product('first_strand', 'Inferred cDNA with retained RNA template', M.MOLECULAR,
                      state=cdna_scene(first_strand, native_rna), inferred=True)
    g.react('rt', 'Extend the annealed RTP through the tRNA and Y5 adapter', K.REVERSE_TRANSCRIPTION,
            ((primed,R.TEMPLATE),(carried_rtp,R.STRUCTURAL),(rt,R.CATALYST),(dntps,R.STRUCTURAL)), (first,))
    forward = g.input('forward', 'Inferred TruSeq Small RNA RP1', M.OLIGO,
                      state=RP1, inferred=True, source=TRUSEQ_SOURCE)
    reverse = g.input('reverse', 'Inferred TruSeq Small RNA RPI family', M.OLIGO,
                      state=RPI, inferred=True, source=TRUSEQ_SOURCE)
    pol = g.input('pml', 'TruSeq Small RNA PML PCR enzyme mix', M.CATALYST)
    rp1_copy = PrimerExtension(first_strand, RP1, len(RP1_FOOTPRINT),
                              'RP1 binds the copied Y5 arm and adds P5. The daughter retains the tRNA '
                              'and the copy of Y3, including the terminal C copied from ddC.')
    rpi_copy = PrimerExtension(rp1_copy.product('RP1 daughter'), RPI, len(TRUSEQ_SMALL_RNA_RA3),
                              'RPI binds the 20-base RA3 tract and adds P7 and i7. The copied terminal C '
                              'falls beyond the RPI contact and outside the bounded duplex.')
    y5_extension = Segment('First 13 bases of Read 1 (Y5 extension)',
                           Y5_DNA[len(TRUSEQ_SMALL_RNA_RA5):] + Y5_C_RNA, inferred=True)
    mature_trna_parts = template.segments[2:5]
    library_construct = Construct((
        RP1.segments[0], Segment('Y5 RA5 copy', TRUSEQ_SMALL_RNA_RA5, 'r1', inferred=True),
        y5_extension, *mature_trna_parts,
        Segment('Y3 read-through before the RA3 tract', Y3_SEQUENCE[:-len(TRUSEQ_SMALL_RNA_RA3)], inferred=True),
        *complement_segments(RPI.segments),
    ), name='Inferred TruSeq library from the native G-discriminator class')
    reciprocal = Construct(complement_segments(rpi_copy.product('RPI daughter').segments))
    if library_construct.top().upper() != reciprocal.top().upper():
        raise ValueError('The derived RP1 and RPI copies must account for the final library')
    library_state = Scene.duplex(library_construct.segments, label=library_construct.name,
                                 unpaired=tuple(part.name + "'" for part in mature_trna_parts if part.is_role_token()))
    amplified = g.product('amplified','Inferred indexed PCR product', M.MOLECULAR,
                          state=library_state, inferred=True)
    residual = g.product('residual_templates', 'Original RNA and first-strand templates after PCR',
                         M.MOLECULAR, state=first.state)
    g.react('pcr', 'Amplify and index the mature-tRNA library in 11 cycles', K.PCR,
            ((first,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(pol,R.CATALYST)),
            (amplified,residual), geometry=StrandPCRGeometry(
                first.state, (PCRStrandContact('cdna', forward.id, RP1, len(RP1_FOOTPRINT)),),
                'RP1 binds first-strand cDNA. Its daughter provides a separate RPI contact.'),
            source=SOURCE + ' ' + TRUSEQ_SOURCE)
    for target, label, extension in (
        ('rt', 'RTP extension across the tRNA', rt_copy),
        ('pcr', 'RP1 contact on the complete Y5 copy', rp1_copy),
        ('pcr', 'RPI contact on the RP1 daughter', rpi_copy),
    ):
        g.annotate(DetailView(target, label, extension.statement, state=extension))
    gel=g.input('gel','8% native PAGE; excise mature-tRNA amplified region',M.SELECTION)
    selected=g.product('selected_gel_slice','Excised native-PAGE slice carrying mature-tRNA amplicons',
                       M.MOLECULAR,state=amplified.state,inferred=True)
    purified=g.product('purified','INFERRED — gel-purified mature-tRNA PCR products',
                       M.MOLECULAR,state=amplified.state,inferred=True)
    library=g.product('library','INFERRED — native-PAGE-purified mature-tRNA library',M.LIBRARY,state=amplified.state,inferred=True)
    outside=g.product('gel_remainder','material outside excised native-PAGE region',M.WASTE)
    residual_after=g.product('residual_after_selection','residual-template recovery through selected slice unresolved',M.MOLECULAR,state=residual.state)
    g.react('page','Excise the mature-tRNA amplicon region from native PAGE',K.SELECTION,
             ((amplified,R.TEMPLATE),(residual,R.TEMPLATE),(gel,R.SELECTION)),(selected,outside,residual_after))
    extraction=g.input('extract_page_slice','Source gel-slice recovery; extraction chemistry unassigned',M.SELECTION)
    slice_remains=g.product('extracted_gel_remains','Remaining gel and non-recovered material',M.WASTE)
    g.react('recover_page_slice','Recover DNA from the excised native-PAGE slice',K.CLEANUP,
             ((selected,R.TEMPLATE),(extraction,R.SELECTION)),(purified,slice_remains),changes_molecule=False)
    g.discard(slice_remains,'Outside recovered cDNA; exact extraction and recovery remain unassigned.')
    g.discard(outside,'outside physically selected gel region; no assignment of a specific RNA class solely from gel selection')
    g.mark_terminal(Terminal(residual_after.id,Disposition.UNRESOLVED,'Source does not assign component-specific recovery of original RNA/cDNA templates.'))
    clone_input=g.product('clone_input','Gel-purified material for clone-based confirmation',
                          M.MOLECULAR,state=purified.state)
    g.react('allocate_clone_check','Allocate gel-purified material for a separate clone check',
             K.SPLIT,((purified,R.TEMPLATE),),(library,clone_input),changes_molecule=False)
    cloning=g.input('strataclone','StrataClone Blunt PCR Cloning Kit',M.CONDITION)
    clone_check=g.product('clone_check','Clone-based confirmation of amplified cDNA sequences',M.QC)
    g.react('confirm_clone','Clone the analytical cDNA for sequence confirmation',K.MAGIC,
             ((clone_input,R.TEMPLATE),(cloning,R.CONDITION)),(clone_check,),
             reason='The defining Methods names the kit and the purpose of the assay. '
                    'The exact vector and recovered clone structures are unassigned.')
    g.mark_terminal(Terminal(clone_check.id,Disposition.QC,'Independent clone confirmation.'))
    run=g.input('hiseq_context','Illumina HiSeq 2500 after source-reported PhiX library clustering',
                M.CONDITION)
    loaded=g.product('sequencing_handoff','Gel-purified tRNA library entering HiSeq acquisition',
                     M.LIBRARY,state=library.state,inferred=True)
    g.react('transfer_to_hiseq','Hand off gel-purified library for HiSeq sequencing',K.GENERIC,
            ((library,R.TEMPLATE),(run,R.CONDITION)),(loaded,),changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=library_construct, primers=(READ_PRIMER,), acquired_roles=('Read 1',),
        read_lengths=READ_LENGTHS, read_uses={'Read 1': 'include'},
        limitation='The published HiSeq 2500 run reports a 100-base single read. The inferred '
                   'small-RNA kit route carries a six-base sample index. The selected index, acquired '
                   'index cycles and full loaded sequencing oligo remain open.',
    ))
    g.declare_reviewed_scope(('trna','alkaline','deacylate','ethanol','precipitate','adapter','annealing','anneal',
                              'rnl2','seal','allocate_rt','rtp','rtp_annealing_condition','anneal_rtp','ssiii','rt_dntps','rt','forward','reverse','pml','pcr','gel','page','extract_page_slice','recover_page_slice','allocate_clone_check','strataclone','confirm_clone','hiseq_context','transfer_to_hiseq','sequencing_handoff'),SOURCE)
    return g.require_publishable()
