"""Published YAMAT native chemistry; unknown kit members remain local roles."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import Disposition, InputRole as R, MaterialKind as M, ProtocolGraph, SequencingPlan, StepKind as K, Terminal, DetailView
from protocol_model import molecule, role
import seqprimers as sp

TITLE='YAMAT-seq — Y-shaped adapter mature-tRNA sequencing'
NOTES='01_yamat_seq.html'
SOURCE='Shigematsu et al., Nucleic Acids Research (2017); <a href="https://doi.org/10.1093/nar/gkx005">doi:10.1093/nar/gkx005</a>, Methods and Results Y-adapter description.'
SUMMARY = ("The view starts with recovered tRNA. Earlier deacylation leaves the tRNA "
           "3′ end available for discriminator-matched Y-adapter ligation. The view ends "
           "at the retained native-PAGE eluate before clone-check sampling and loading.")
CAVEAT=('Published discrepancy: Methods, “Y-shaped adapter design”, specifies Y-3′-AD '
        '5′-/5Phos/GTATCCAGTTGGAATTCTCGGGTGCCAAGG/3ddC/-3′; Results, Y-AD description, '
        'instead says its 3′ end is OH. The model uses the explicit Methods ordering specification; '
        'the physical reagent remains uncertain. The annealing view shows both nicks in the '
        'published synthetic tRNA-Asp/GUC and Y5-C example, with three adjacent acceptor-stem pairs. '
        'INFERRED — kit primer boundaries and full cDNA extent remain unassigned.')
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_ENDING=('The defining experiment used 100-nt single-read HiSeq2500 sequencing after PhiX clustering. '
                    'The selected kit members, native index width and library sequencing-primer landing remain unassigned in this source pass.')
SHOW_READ_CONTENT=False
READ_SPECS = (sp.read_spec("Read 1", 100, "Mature-tRNA-derived cDNA from the HiSeq 2500 run",
                          "include"),)
READ_SPECS_NOTE = ("The reported 100 bases describe single-read acquisition. Conditional TruSeq "
                   "Small RNA primer contacts shown in the preparation explain compatible copying. "
                   "They leave sequencing-primer entry, selected index member and index width unassigned.")
ACQUIRED_ROLES=('Read 1',)
READ_LENGTHS={'Read 1':100}
Y3_SEQUENCE='GTATCCAGTTGGAATTCTCGGGTGCCAAGG'
RTP_REFERENCE = 'G' + revcomp(TRUSEQ_SMALL_RNA_RA3)
RTP_SOURCE = ('Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA RTP; '
              'conditional contact on the Y-3′-AD Methods order')
Y5_DNA='GTTCAGAGTTCTACAGTCCGACGATCACTGGATACTG'
Y3=Segment('Y-3-prime-AD',Y3_SEQUENCE,note='DNA; source ordered 5P')
DDC=Segment('terminal ddC','C',note='physical additional 3′ dideoxycytidine from /3ddC/')
Y5_C_RNA='GC'
SYNTHETIC_TRNA='UCCUCGUUAGUAUAGUGGUGAGUAUCCCCGCCUGUCACGCGGGAGACCGGGGUUCGAUUCCCCGACGGGGAGCCA'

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
    sc=Scene();parts=[Segment('Y5 DNA',Y5_DNA),Segment('Y5-C terminal RNA',Y5_C_RNA),
                       Segment('synthetic tRNA-Asp/GUC',SYNTHETIC_TRNA[:-3]),
                       Segment('RNA CCA',SYNTHETIC_TRNA[-3:]),Y3,DDC]
    sc.strand('ligated',parts,label='published representative after both nicks are sealed',mod3='/3ddC/')
    sc.junction('ligated','Y5-C terminal RNA','synthetic tRNA-Asp/GUC','Rnl2 ligation')
    sc.junction('ligated','RNA CCA',Y3.name,'Rnl2 ligation')
    return sc


def rtp_contact_scene():
    contact = Segment('Y3 RA3-derived tract and ordered ddC', TRUSEQ_SMALL_RNA_RA3 + DDC.top)
    if not Y3_SEQUENCE.endswith(TRUSEQ_SMALL_RNA_RA3):
        raise ValueError('The Y3 oligo must supply the vendor RA3 interval')
    sc = Scene()
    sc.strand('ligated Y3 end', [Segment('Y3 stem-proximal sequence', Y3_SEQUENCE[:-len(TRUSEQ_SMALL_RNA_RA3)]),
                                contact], mod3='/3ddC/')
    sc.anneal('RTP reference', [Segment('Vendor RTP', RTP_REFERENCE, inferred=True)],
              to='ligated Y3 end', pair=('Vendor RTP', contact.name),
              label='INFERRED — vendor RTP reference on the Methods ddC order')
    return sc



def vendor_pcr_references(first_strand):
    """Vendor RP1 and RPI contacts if RT copied through Y5."""
    footprint = TRUSEQ_SMALL_RNA_RA5[:-5]
    if not Y5_DNA.startswith(footprint):
        raise ValueError('The Y5 adapter must supply the vendor RP1 interval')
    template = Construct((
        Segment('Vendor RTP', RTP_REFERENCE, inferred=True),
        *first_strand.strands['cdna'].segs[1:-1],
        Segment('Copied Y5 arm', revcomp(Y5_DNA), inferred=True),
    ), name='Representative cDNA conditional on copying through Y5')
    primer = Construct((Segment('Vendor RP1', P5 + footprint, inferred=True),),
                       name='Illumina RP1 vendor reference')
    rp1_copy = PrimerExtension(template, primer, len(footprint),
                               'Vendor RP1 binds the complementary Y5 interval.')
    indexed_primer = Construct((
        Segment('Vendor RPI P7 tail', P7, inferred=True),
        Segment('Vendor RPI index slot', 'N' * 6, placeholder=True, inferred=True,
                feature=feature('yamat.vendor_reference_index', 'sample_index', 'unknown')),
        Segment('Vendor RPI common arm', TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ), name='Illumina RPI vendor reference')
    rpi_copy = PrimerExtension(
        rp1_copy.product('Conditional RP1 daughter'), indexed_primer,
        len(TRUSEQ_SMALL_RNA_RA3),
        'Vendor RPI binds the copied RA3 interval, leaving the terminal ddC-derived base outside the contact.')
    return rp1_copy, rpi_copy

def cdna_scene(retained_rna=None):
    sc=Scene()
    sc.strand('cdna',[role('kit RTP-derived DNA, extent unassigned',inferred=True),
                       role('Y3-derived DNA copy, RTP boundary unassigned',inferred=True),
                       role('tRNA DNA copy, RT extent unassigned',inferred=True),
                       role('Y5-derived DNA copy, extent unassigned',inferred=True)],label='INFERRED — first-strand cDNA')
    # RT does not consume or hydrolyze the RNA template.
    template = (ligated_scene() if retained_rna is None else retained_rna).strands['ligated']
    sc.strand('rna', template.segs, mod3=template.mod3,
              label='Representative covalently adapted RNA/DNA template after RT')
    sc.note('rna', 'Both earlier Rnl2 seals and the physical terminal ddC remain on this '
            'representative template. The location and extent of hybrid pairing are unassigned.')
    return sc


def library_scene():
    parts=[role('kit P5/read-entry DNA',inferred=True),role('Y5/tRNA/Y3-derived cDNA',inferred=True),
           role('sample index, width unassigned',molecular_feature=feature('yamat_index','sample_index','unknown'),inferred=True),
           role('kit P7 DNA',inferred=True)]
    return Scene.duplex(parts,label='INFERRED — selected native kit PCR library',
                         unpaired=tuple(s.name+"'" for s in parts))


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
    rtp=g.input('rtp','TruSeq Small RNA kit RTP; study revision unassigned',M.OLIGO,
                state=molecule('RTP',(role('native RTP primer'),)))
    anneal_rtp=g.input('rtp_annealing_condition','70 °C for 2 minutes, then cool on ice',M.CONDITION)
    primed=g.product('rtp_primed_rna','Ligated tRNA and annealed RTP in the RT preparation',
                     M.MOLECULAR,state=sealed.state)
    carried_rtp=g.product('carried_rtp','RTP already added to the ligated RNA aliquot',
                          M.OLIGO,state=rtp.state)
    g.react('anneal_rtp','Anneal RTP to ligated tRNA before adding the RT mix',K.HYBRIDIZATION,
             ((rt_aliquot,R.TEMPLATE),(rtp,R.STRUCTURAL),(anneal_rtp,R.CONDITION)),
             (primed,carried_rtp))
    g.annotate(DetailView('anneal_rtp', 'INFERRED — RTP contact on the ordered Y3 adapter',
                          RTP_SOURCE + '. The study kit revision and occupied primer remain open.',
                          state=rtp_contact_scene()))
    rt=g.input('ssiii','SuperScript III in the added reverse-transcription mix',M.CATALYST)
    dntps=g.input('rt_dntps','dNTP component of the same reverse-transcription mix',M.MOLECULAR)
    first=g.product('first_strand','INFERRED — cDNA with retained RNA template',M.MOLECULAR,state=cdna_scene(primed.state),inferred=True)
    g.react('rt','Extend the annealed RTP at 55 °C for 60 minutes',K.REVERSE_TRANSCRIPTION,
             ((primed,R.TEMPLATE),(carried_rtp,R.STRUCTURAL),(rt,R.CATALYST),(dntps,R.STRUCTURAL)),(first,))
    f=g.input('forward','TruSeq Small RNA forward library primer; kit member unassigned',M.OLIGO)
    r=g.input('reverse','TruSeq Small RNA indexed reverse library primer; kit member unassigned',M.OLIGO)
    pol=g.input('pml','TruSeq Small RNA PML PCR enzyme mix;11cycles',M.CATALYST)
    amplified=g.product('amplified','INFERRED — native indexed PCR product',M.MOLECULAR,state=library_scene(),inferred=True)
    residual=g.product('residual_templates','original RNA and first-strand templates after PCR; physical recovery unassigned',M.MOLECULAR,state=first.state)
    g.react('pcr','INFERRED — eleven-cycle library PCR on actual first-strand input',K.PCR,
             ((first,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pol,R.CATALYST)),(amplified,residual),
             geometry=PCRGeometry.unavailable(first.state,reason='The retained RT-derived single DNA strand would support the reference RP1 '
                     'contact only if extension copied the complete Y5 end. The RPI example depends '
                     'on the RP1 daughter. The historical primer pair and occupied sites remain open.'),
             source=SOURCE)
    rp1_reference, rpi_reference = vendor_pcr_references(first.state)
    for title, reference in (
        ('RP1 contact on a complete Y5 copy', rp1_reference),
        ('RPI contact on the RP1 daughter', rpi_reference),
    ):
        g.annotate(DetailView(
            'pcr', 'INFERRED — ' + title,
            'Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA. '
            'The reference requires copying the Y5 arm and using the vendor orders. '
            'Native first-strand reach and historical kit revision remain open.',
            state=reference.rows()))
    reference_product = tuple(rpi_reference.product())
    role_names = tuple(part.name + "'" for part in reference_product if part.is_role_token())
    g.annotate(DetailView(
        'pcr', 'INFERRED — amplicon derived from the two reference contacts',
        'The vendor-reference RPI copies the actual representative RP1 daughter in this '
        'conditional route. The historical primer pair and study index remain unresolved.',
        state=Scene.duplex(list(reference_product), unpaired=role_names,
                           label='Conditional RP1 and RPI daughter duplex')))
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
        acquired_roles=ACQUIRED_ROLES,
        read_lengths=READ_LENGTHS,
        read_uses={'Read 1': 'include'},
        limitation=SEQUENCING_ENDING,
    ))
    g.declare_reviewed_scope(('trna','alkaline','deacylate','ethanol','precipitate','adapter','annealing','anneal',
                              'rnl2','seal','allocate_rt','rtp','rtp_annealing_condition','anneal_rtp','ssiii','rt_dntps','rt','forward','reverse','pml','pcr','gel','page','extract_page_slice','recover_page_slice','allocate_clone_check','strataclone','confirm_clone','hiseq_context','transfer_to_hiseq','sequencing_handoff'),SOURCE)
    return g.require_publishable()
