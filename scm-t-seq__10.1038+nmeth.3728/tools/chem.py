"""scM&T-seq: local source-qualified physical separation and native branch inputs."""
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_model import role
from protocol_graph import (DetailView, Disposition, Terminal, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind)
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import seqprimers as sp

TITLE='scM&T-seq — transcriptome and DNA methylome'
NOTES='01_scm-t-seq.html'
SOURCE='<a href="https://doi.org/10.1038/nmeth.3728">Angermueller et al., Nature Methods2016</a>, OnlineMethods82–88; explicitly cited2015G&T-seq and2014scBS-seq component scopes are named locally.'
SUMMARY = ("Two libraries from the same cell use paired-end 125-base sequencing. "
           "The RNA reads report transcripts. The bisulfite library reports genomic "
           "methylation through C/T calls after copying. Acquired index cycles and "
           "native sequencing-primer positions remain unassigned.")
CAVEAT='The native graph retains source-specific intermediates and both125bp paired-end outputs. Historical Nextera XT end/primer geometry, selected index members and acquired index cycles remain unassigned. The cited2015G&T TSO has AC+rGrG+G; this is an explicitly source-qualified inherited reference, not a laterACAT substitution. The exact2016TSO/linker assignment remains inferred. Primer-derived sequenced DNA is not an experimentally discarded fraction; exact concatemer assembly remains unresolved.'

# Exact components read in the cited2015G&T article, pp.13–14.
SMART_HANDLE='AAGCAGTGGTATCAACGCAGAGT'
CAPTURE_LINKER='AC'
G_AND_T_TSO_LINKER='AC'
CAPTURE=SMART_HANDLE+CAPTURE_LINKER+'T'*30+'VN'
ISPCR=SMART_HANDLE
TSO_WRITTEN=SMART_HANDLE+G_AND_T_TSO_LINKER+'rGrG+G'
# Smallwood2014 Methods prints these handles and PE1;2016 explicitly replaces N9 with N6.
DNA_H1='CTACACGACGCTCTTCCGATCT'
DNA_H2='TGCTGAACCGCTCTTCCGATCT'
DNA_PE1=il.P5+il.TRUSEQ_READ1[4:]
N_RANDOM=6
RNA_INDEX=feature('scmandt_rna_sample_index','sample_index','unknown',group='paired_cell',part='RNA well/library identity; member and native position unassigned')
DNA_INDEX=feature('scmandt_dna_ipcrtag','sample_index','unknown',group='paired_cell',part='matched DNA well/library identity; member and width unassigned')
RNA=Construct([role('native XT end regions; arrangement and index width unassigned',inferred=True,molecular_feature=RNA_INDEX),role('transcript-derived cDNA fragment'),role('opposite native XT end region; architecture unassigned',inferred=True)],name='scM&T RNA library')
DNA=Construct([Segment('source PE1.0',DNA_PE1),Segment('oligo1 random hexamer','N'*N_RANDOM,placeholder=True),role('DNA-copy sequence reflecting bisulfite conversion'),Segment('opposite random-priming hexamer','N'*N_RANDOM,placeholder=True),role('native iPCRTag-associated end; strand/index architecture unassigned',inferred=True,molecular_feature=DNA_INDEX)],name='scM&T methylome library')
RP=();DP=()
FINAL_LIBRARIES=(('RNA library',RNA,RP,'INFERRED native XT end roles — transcriptome endpoint; no default completed XT shell.','Published125bp paired-end reads.'),('DNA methylome library',DNA,DP,'INFERRED native opposite end — PE1 and random-hexamer components are source-qualified; native iPCRTag assembly unassigned.','Published125bp paired-end reads; index acquisition unassigned.'))
SEQUENCING_UNAVAILABLE='Physical native sequencing-primer sites and selected iPCRTag/index species remain unassigned within this capped reconstruction. Canonical arm compatibility is not proof of acquired index reads.'
READ_SPECS = {
    library: (
        sp.read_spec('Read 1', 125, first, 'include'),
        sp.read_spec('Read 2', 125, second, 'include'),
        sp.read_spec('Index 1 (i7)', 'unassigned', 'Index acquisition and cycles unassigned', 'undetermined'),
        sp.read_spec('Index 2 (i5)', 'unassigned', 'Index acquisition and cycles unassigned', 'undetermined'),
    )
    for library, first, second in (
        ('RNA library', 'Transcript-derived cDNA', 'Opposite end of the transcript-derived insert'),
        ('DNA methylome library', 'DNA methylation signal after trimming the six-base random-priming prefix',
         'Opposite end of the bisulfite-derived insert after trimming its six-base random-priming prefix'),
    )
}


def oligos():
    return (f'G&T2015 inherited capture primer:5′-biotin-triethyleneglycol-{CAPTURE}-3′',f'G&T2015 TSO reference:5′-{SMART_HANDLE}<inf>{G_AND_T_TSO_LINKER}</inf>rGrG+G-3′',f'G&T2015 ISPCR:5′-{ISPCR}-3′',f'scM&T oligo1:5′-{DNA_H1}NNNNNN-3′; native5′modification assignment unassigned',f'scM&T oligo2:5′-{DNA_H2}NNNNNN-3′',f'inherited PE1.0:5′-{DNA_PE1}-3′')


def populations(*names):
    sc=Scene()
    for i,name in enumerate(names):sc.strand('species_'+str(i),[role(name)],label=name)
    return sc


def capture_primer():
    sc=Scene();sc.strand('capture',[Segment('SMART handle',SMART_HANDLE),Segment('capture linker',CAPTURE_LINKER),Segment('dT30VN','T'*30+'VN',placeholder=True)],label='G&T2015 source capture oligo',mod5='biotin-triethyleneglycol')
    return sc


def rna_state(switched=False):
    sc = Scene()
    parts = [
        Segment('capture-derived SMART handle', SMART_HANDLE),
        Segment('capture linker', CAPTURE_LINKER),
        Segment('dT30VN', 'T' * 30 + 'VN', placeholder=True),
        role('antisense transcript cDNA'),
    ]
    if switched:
        parts.append(role('copied G&T TSO boundary; native extension extent unassigned', inferred=True))
    sc.strand('cDNA', parts, label='single-strand cDNA; complete first-copy geometry unassigned',
              mod5='biotin-triethyleneglycol')
    sc.strand('RNA', [role('independent RNA template population; later recovery/degradation unassigned')])
    return sc

def first_dna_copies():
    sc=Scene();sc.strand('first copies',[Segment('oligo1 handle',DNA_H1),Segment('N6','N'*N_RANDOM,placeholder=True),role('first-primer DNA extension copies; native extent unassigned')],label='oligo1-derived DNA strand classes',mod5='native5′modification unassigned')
    sc.strand('original DNA',[role('carried converted DNA originals with U and retained methylcytosine; partition unassigned')])
    return sc


def methylome_pcr_template():
    return Construct([
        Segment('oligo1-derived handle', DNA_H1),
        Segment('First random hexamer', 'N' * N_RANDOM, placeholder=True),
        role('Bisulfite-derived DNA insert'),
        Segment('Opposite random hexamer', 'N' * N_RANDOM, placeholder=True),
        Segment('Oligo2-derived reverse region', revcomp(DNA_H2)),
    ],name='Representative paired oligo1/oligo2 precursor')


def methylome_copy_population(template):
    insert = 'Bisulfite-derived DNA insert'
    scene = Scene.duplex(list(template),label=template.name,unpaired=(insert + "'",))
    scene.strand('other DNA lineages', [
        role('Possible originals and incompletely copied DNA; occupancy and recovery unassigned')
    ])
    return scene

def cleanup(g,key,template,reagent,library=False):
    select=g.input(key+'_selection',reagent,MaterialKind.SELECTION)
    kept=g.product(key+'_retained','source-recovered '+template.label,MaterialKind.LIBRARY if library else MaterialKind.MOLECULAR,state=template.state,chemical_state=template.chemical_state)
    waste=g.product(key+'_waste','physically removed bead supernatant and washes',MaterialKind.WASTE)
    g.react(key,'Recover source bead-selected fraction',StepKind.CLEANUP,((template,InputRole.TEMPLATE),(select,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
    g.discard(waste,'Physically removed source fractions; individual RNA/primer/hydrolysate partition is not assumed complete.')
    return kept


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells = g.input('es_cells', 'E14 mouse embryonic stem cells', MaterialKind.BIOLOGICAL, primary=True)
    gate = g.input('live_low_dna_gate', 'ToPro-3 and Hoechst 33342 FACS gate for live G0/G1 cells',
                   MaterialKind.SELECTION)
    selected = g.product('selected_cell', 'One live cell selected for low DNA content',
                         MaterialKind.BIOLOGICAL)
    excluded = g.product('nonselected_cells', 'Cells outside the selected single-cell allocation',
                         MaterialKind.BIOLOGICAL)
    g.react('sort_cell', 'Select a live G0/G1 cell by FACS', StepKind.SELECTION,
            ((cells, InputRole.TEMPLATE), (gate, InputRole.SELECTION)), (selected, excluded),
            changes_molecule=False)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             'Other cells are outside this single-cell library preparation.'))
    collection = g.input('facs_collection_buffer', 'RLT Plus buffer with SUPERase-In',
                         MaterialKind.CONDITION)
    lysate = g.product('lysate', 'Single-cell RLT Plus/SUPERase-In lysate', MaterialKind.BIOLOGICAL,
                       state=populations('genomic DNA','poly(A) RNA'))
    g.react('collect_for_lysis', 'Collect the selected cell in lysis buffer', StepKind.GENERIC,
            ((selected, InputRole.TEMPLATE), (collection, InputRole.CONDITION)), (lysate,),
            changes_molecule=False)
    g.declare_reviewed_scope((cells.id, gate.id, 'sort_cell', collection.id, 'collect_for_lysis'),
                             'Angermueller et al. 2016, Methods, scM&T-seq, PMC4770512 line 84')
    beads=g.input('bead_capture','G&T2015 biotin-triethyleneglycol oligo(dT) streptavidin beads',MaterialKind.SELECTION,state=capture_primer())
    rna=g.product('rna_fraction','bead-bound poly(A) RNA fraction',MaterialKind.MOLECULAR,state=populations('poly(A) RNA on the retained oligo(dT) capture beads; native pairing unassigned'))
    dna=g.product('dna_fraction','genomic DNA supernatant plus retained washes',MaterialKind.MOLECULAR,state=populations('genomic DNA'))
    g.react('separate','Capture RNA; physically transfer DNA supernatant and washes',StepKind.AFFINITY_CAPTURE,((lysate,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(rna,dna),changes_molecule=False)
    rt_source = 'Cited Macaulay et al. G&T-seq 2015, Online Methods pp. 13–14'
    rt = g.input('rt', 'SuperScript II activity in the RT master mix',
                 MaterialKind.CATALYST, source=rt_source)
    tso_state=Scene();tso_state.strand('TSO',[Segment('SMART handle',SMART_HANDLE),Segment('inherited AC linker',G_AND_T_TSO_LINKER,inferred=True),Segment('rGrG+G','GGG',note='Source first two residues are RNA G; terminal residue is LNA G')],label='G&T2015 inherited reference, native2016 linker assignment inferred')
    tso=g.input('tso','G&T2015 TSO in the same RT master mix; native linker assignment inferred',MaterialKind.OLIGO,state=tso_state,inferred=True)
    switched_view = rna_state(True)
    handle, = (part for part in tso.state.strands['TSO'].segs if part.name == 'SMART handle')
    incoming = switched_view.strands['cDNA']
    switched_view.strand('full-switch cDNA', [
        *incoming.segs, Segment('copied TSO handle', revcomp(handle.top), inferred=True),
    ], mod5=incoming.mod5, label='INFERRED — selected cDNA with a fully copied TSO site')
    switched=g.product('rna_switched','template-switched single-strand cDNA mixture',
                       MaterialKind.MOLECULAR,state=switched_view,inferred=True)
    g.react('rna_rt', 'INFERRED inherited TSO choice — reverse-transcribe and template-switch on the capture beads',
            StepKind.REVERSE_TRANSCRIPTION,
            ((rna, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
            (switched,), source=rt_source)
    g.annotate(DetailView('rna_rt', 'First-strand intermediate during bead-bound RT',
        'The retained bead-bound capture oligo primes cDNA. Template switching occurs within the same RT incubation.',
        rna_state()))
    ispcr=g.input('ispcr','G&T2015 ISPCR species; two complete native sites are not assumed on ss input',MaterialKind.OLIGO,state=Construct([Segment('2015 ISPCR primer', ISPCR)], name='G&T2015 ISPCR'))
    pol=g.input('rna_preamplification_polymerase','G&T2015 KAPAHiFi reference; individual2016 cycle choice unassigned',MaterialKind.CATALYST)
    first_geometry = StrandPCRGeometry(
        switched.state,
        (PCRStrandContact('full-switch cDNA', ispcr.id, ispcr.state, len(ispcr.state)),),
        'On the selected complete-switch cDNA, the inherited ISPCR pairs to the copied '
        'TSO handle. Shorter and unoccupied molecules remain unresolved.',
        template_id=switched.id, symmetric_species=True)
    first_copy, = first_geometry.bindings()
    reciprocal_copy = PrimerExtension(
        first_copy.product('First ISPCR copy'), ispcr.state, len(ispcr.state),
        'The same ISPCR species primes the copied capture handle.')
    indexed_boundary = reciprocal_copy.product('Conditional full-switch ISPCR product')
    preamp_view = Scene.duplex(
        list(indexed_boundary), label='INFERRED — eligible full-switch cDNA copies after ISPCR',
        unpaired=tuple(part.name + "'" for part in indexed_boundary if part.is_role_token()),
    )
    preamp_view.strand('carried RNA', [role('Possible co-carried original RNA and other material')])
    preamp=g.product('rna_preamp','amplified full-length cDNA mixture',
                     MaterialKind.MOLECULAR,state=preamp_view,inferred=True)
    g.react('rna_preamp_pcr','Amplify native template-switched cDNA',StepKind.PCR,((switched,InputRole.TEMPLATE),(ispcr,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(preamp,),geometry=first_geometry,source=rt_source)
    g.annotate(DetailView(
        'rna_preamp_pcr', 'INFERRED — reciprocal ISPCR contacts on a complete-switch reference',
        'The first ISPCR extension requires a complete copy of the TSO handle. '
        'Its product presents the reciprocal site from the capture primer. The complete population and native PCR geometry remain unresolved.',
        [*first_copy.rows(), *reciprocal_copy.rows()],
    ))
    preamp=cleanup(g,'rna_preamp_cleanup',preamp,'G&T2015 reference1:1AMPure recovery; exact2016 elution choice unassigned')
    trans=g.input('xt_transposome','historical NexteraXT native loaded adapters; strands/gaps unassigned',MaterialKind.ADAPTER)
    tn5=g.input('xt_tn5','source NexteraXT one-fifth-volume preparation',MaterialKind.CATALYST)
    tagged=g.product('rna_tagged','actual native XT-tagged cDNA strand classes',MaterialKind.MOLECULAR,state=populations('native XT-tagged cDNA; transferred strands/gaps unassigned','carried RNA/other reaction species; native partition unassigned'))
    other=g.product('rna_other_ends','other XT insertion/end classes',MaterialKind.MOLECULAR)
    g.react('rna_tagment','Tagment recovered cDNA',StepKind.TAGMENTATION,((preamp,InputRole.TEMPLATE),(trans,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,other))
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Nonamplification does not prove physical removal; source cleanup recovery unassigned.'))
    xt_guide = 'Illumina Nextera XT 15031942 Rev. C, Neutralize NTA, PCR Amplification and PCR Clean-Up'
    nt = g.input('xt_neutralizer', 'Guide Neutralize Tagment Buffer', MaterialKind.CONDITION,
                 source=xt_guide, inferred=True)
    quenched = g.product('rna_neutralized', 'Neutralized tagged cDNA preparation',
                         MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    g.react('rna_xt_quench', 'INFERRED — neutralize the Nextera XT reaction', StepKind.QUENCHING,
            ((tagged, InputRole.TEMPLATE), (nt, InputRole.CONDITION)), (quenched,),
            changes_molecule=False, source=xt_guide)
    xf=g.input('xt_forward','native XT forward indexing primer; selected species unassigned',MaterialKind.OLIGO)
    xr=g.input('xt_reverse','native XT reverse indexing primer; selected species unassigned',MaterialKind.OLIGO)
    xp = g.input('xt_polymerase', 'Nextera XT PCR Master Mix reference',
                 MaterialKind.MOLECULAR, source=xt_guide, inferred=True)
    enzyme = g.product('xt_pcr_enzyme', 'Polymerase in the same XT Master Mix',
                       MaterialKind.CATALYST, inferred=True)
    other_mix = g.product('xt_pcr_components', 'Other components of the same XT Master Mix',
                          MaterialKind.MOLECULAR, inferred=True)
    g.react('xt_pcr_inventory', 'INFERRED — identify PCR Master Mix contributions',
            StepKind.GENERIC, ((xp, InputRole.TEMPLATE),), (enzyme, other_mix),
            changes_molecule=False, source=xt_guide)
    g.declare_reviewed_scope(('xt_pcr_inventory',), xt_guide)
    rna_lib=g.product('rna_library','scM&T RNA library',MaterialKind.LIBRARY,state=RNA,inferred=True)
    g.react('rna_index_pcr','Complete source XT RNA library',StepKind.PCR,
            ((quenched,InputRole.TEMPLATE),(xf,InputRole.STRUCTURAL),(xr,InputRole.STRUCTURAL),
             (enzyme,InputRole.CATALYST),(other_mix,InputRole.STRUCTURAL)),(rna_lib,),
            geometry=PCRGeometry.unavailable(quenched.state,reason='The neutralized tagged material '
                'enters PCR. Native primer identities, gap-fill products and cycling remain open.'))
    rna_lib = cleanup(g, 'rna_xt_cleanup', rna_lib,
                      'INFERRED — AMPure XP PCR Clean-Up, ' + xt_guide, library=True)
    rna_run_source = "Angermueller et al. (2016), Online Methods, Sample collection & Single-cell sequencing"
    peers = g.input('rna_peer_libraries',
                    'Other separately prepared one-fifth-volume Nextera XT transcriptome libraries',
                    MaterialKind.LIBRARY, source=rna_run_source)
    rna_pool = g.product('rna_indexed_pool', 'Multiplexed RNA libraries for one HiSeq 2000 lane',
                         MaterialKind.LIBRARY, state=rna_lib.state, inferred=rna_lib.inferred)
    g.react('rna_pool_libraries', 'Pool indexed RNA libraries for the reported sequencing lane',
            StepKind.POOL, ((rna_lib,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)), (rna_pool,),
            changes_molecule=False, source=rna_run_source)
    sequencer = g.input('hiseq2000', 'Illumina HiSeq 2000', MaterialKind.CONDITION,
                        source=rna_run_source)
    rna_submitted = g.product('rna_sequencing_pool', 'RNA library pool at the selected HiSeq 2000 lane',
                              MaterialKind.LIBRARY, state=rna_pool.state)
    g.react('submit_rna_pool', 'Submit the indexed RNA pool as its own lane contribution',
            StepKind.GENERIC, ((rna_pool,InputRole.TEMPLATE),(sequencer,InputRole.CONDITION)),
            (rna_submitted,), changes_molecule=False, source=rna_run_source)
    g.declare_reviewed_scope((peers.id, 'rna_pool_libraries', rna_pool.id, sequencer.id,
                              'submit_rna_pool', rna_submitted.id), rna_run_source)
    g.sequence(rna_submitted, SequencingPlan(library=RNA, acquired_roles=('Read 1','Read 2'),
                                       read_lengths={'Read 1':125,'Read 2':125},
                                       limitation=SEQUENCING_UNAVAILABLE))
    dna=cleanup(g,'dna_recovery',dna,'G&T-style AMPure recovery; defining2016 DNA elution10µlH2O')
    bisulfite_source = "Angermueller et al. (2016), Online Methods, Library preparation and sequencing"
    reagent = g.input('bisulfite', 'EZ DNA Methylation-Direct bisulfite reagent',
                      MaterialKind.CONDITION, source=bisulfite_source)
    conversion_beads = g.input('bisulfite_ampure', 'AMPure XP beads present during conversion',
                               MaterialKind.CONDITION, source=bisulfite_source)
    converted_mixture = g.product(
        'dna_conversion_mixture', 'Bisulfite-treated genomic DNA before desulfonation',
        MaterialKind.MOLECULAR,
        state=populations('Bisulfite-treated genomic DNA; sulfonated intermediates can remain'))
    g.react('dna_bisulfite', 'Bisulfite-treat purified genomic DNA with AMPure XP present',
            StepKind.CHEMICAL_CONVERSION, ((dna, InputRole.TEMPLATE),
                                           (reagent, InputRole.CONDITION),
                                           (conversion_beads, InputRole.CONDITION)),
            (converted_mixture,), source=bisulfite_source)
    recovery_beads = g.input('bisulfite_zymo_beads', 'Zymo magnetic purification beads',
                             MaterialKind.SELECTION, source=bisulfite_source)
    recovery_buffer = g.input('bisulfite_workup', 'Desulfonation and first-strand synthesis elution',
                              MaterialKind.CONDITION, source=bisulfite_source)
    converted = g.product(
        'dna_converted', 'Converted genomic DNA recovered directly in first-strand synthesis mix',
        MaterialKind.MOLECULAR,
        state=populations('Converted DNA after desulfonation: U at deaminated C sites; retained methylcytosines'))
    discarded = g.product('bisulfite_discarded', 'Removed magnetic-purification and desulfonation fractions',
                          MaterialKind.WASTE)
    g.react('recover_converted_dna', 'Desulfonate and purify DNA on magnetic beads',
            StepKind.CLEANUP, ((converted_mixture, InputRole.TEMPLATE),
                               (recovery_beads, InputRole.SELECTION),
                               (recovery_buffer, InputRole.CONDITION)), (converted, discarded),
            source=bisulfite_source)
    g.discard(discarded, 'Removed during DNA recovery. Molecular carryover remains open.')
    g.declare_reviewed_scope(('bisulfite_ampure', 'bisulfite_zymo_beads', 'bisulfite_workup',
                              'recover_converted_dna'), bisulfite_source)
    one_state=Scene();one_state.strand('oligo1',[Segment('inherited handle',DNA_H1),Segment('random hexamer','N'*N_RANDOM,placeholder=True)],label='source-qualified scBS handle,2016 N6 substitution;5′modification unassigned',mod5='native5′chemistry unassigned')
    one=g.input('dna_oligo1','oligo1 with source N6 substitution; biotin capture omitted',MaterialKind.OLIGO,state=one_state)
    kl=g.input('dna_klenow','inherited scBS Klenowexo− strand synthesis',MaterialKind.CATALYST)
    copies=g.product('dna_first_copies','first-primer extension products plus carried DNA',MaterialKind.MOLECULAR,state=first_dna_copies())
    g.react('dna_first_synthesis','Repeated scBS-style first-strand synthesis with N6 oligo1',StepKind.EXTENSION,((converted,InputRole.TEMPLATE),(one,InputRole.STRUCTURAL),(kl,InputRole.CATALYST)),(copies,))
    exo=g.input('dna_exoi','inherited scBS exonucleaseI excess-primer digestion',MaterialKind.CATALYST)
    digested = g.product('dna_after_exoi', 'First-strand DNA and primer digestion products in one mixture',
                         MaterialKind.MOLECULAR, state=copies.state)
    g.react('dna_exonuclease', 'Digest excess first-strand primers', StepKind.DIGESTION,
            ((copies, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (digested,))
    digested=cleanup(g,'dna_first_cleanup',digested,'inherited scBS0.8×AMPure recovery; no streptavidin capture')
    two=g.input('dna_oligo2','oligo2 with source N6 substitution',MaterialKind.OLIGO,state=Construct([Segment('oligo2 handle',DNA_H2),Segment('random hexamer','N'*N_RANDOM,placeholder=True)]))
    methylome_template=methylome_pcr_template()
    completed=g.product('dna_second_copies','oligo1/oligo2-derived DNA copy population',
                        MaterialKind.MOLECULAR,state=methylome_copy_population(methylome_template),
                        chemical_state=methylome_template, inferred=True)
    g.react('dna_second_synthesis','Copy complementary strands with oligo2',StepKind.EXTENSION,((digested,InputRole.TEMPLATE),(two,InputRole.STRUCTURAL),(kl,InputRole.CATALYST)),(completed,))
    completed=cleanup(g,'dna_extra_cleanup',completed,'defining2016 extra0.8×AMPureXP between second synthesis and PCR')
    pe1=PCRPrimer('Inherited PE1.0',DNA_PE1,anneal_nt=len(DNA_H1))
    f=g.input('dna_pe1','inherited PE1.0 forward primer',MaterialKind.OLIGO,
              state=Construct([Segment('PE1.0 primer',pe1.sequence)]))
    r=g.input('dna_ipcrtag','inherited indexed iPCRTag family; native selected strand/member/width unassigned',MaterialKind.OLIGO)
    dp=g.input('dna_pcr_polymerase','inherited scBS KAPAHiFi reference; selected2016 cycle choice unassigned',MaterialKind.CATALYST)
    dna_lib=g.product('dna_library','scM&T methylome library',MaterialKind.LIBRARY,state=DNA,inferred=True)
    contam=g.product('primer_derived_library','primer-derived non-genomic DNA represented among source reads; assembly/formation stage unassigned',MaterialKind.LIBRARY,state=populations('primer-derived non-genomic DNA: exact native molecular assembly unassigned'))
    g.react('dna_pcr','Amplify native oligo-derived copies with PE1.0/iPCRTag',StepKind.PCR,((completed,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(dp,InputRole.CATALYST)),(dna_lib,contam),geometry=PCRGeometry.regional(
        completed.chemical_state,pe1,reverse_pool='Indexed iPCRTag family',
        reverse_region='Oligo2-derived reverse region',
        statement='PE1.0 lands at the inherited oligo1-derived end of the paired copy. '
                  'The opposite region derives from oligo2; no selected iPCRTag strand is assigned.'))
    final_beads=g.input('dna_final_beads','inherited scBS0.8×AMPure post-PCR recovery; exact2016 native-class recovery unassigned',MaterialKind.SELECTION)
    final_dna = g.product('dna_final_library',
                          'Purified methylome library carrying graph-represented target and primer-derived DNA',
                          MaterialKind.LIBRARY, state=dna_lib.state)
    final_waste=g.product('dna_final_waste','physically removed post-PCR bead supernatant/washes',MaterialKind.WASTE)
    g.react('dna_final_cleanup','Recover coexisting library classes through source bead purification',StepKind.CLEANUP,((dna_lib,InputRole.TEMPLATE),(contam,InputRole.TEMPLATE),(final_beads,InputRole.SELECTION)),(final_dna,final_waste),changes_molecule=False)
    g.discard(final_waste,'Bead supernatant/washes physically removed; this is not a claim that all primer-derived species were excluded.')
    g.annotate(DetailView(
        'dna_final_library', 'Sequenced non-genomic DNA in the same recovered library',
        'The selected library retains the target DNA and co-recovered primer-derived DNA. '
        'The assembly and class-specific recovery of the primer-derived material remain unassigned.',
        state=contam.state,
    ))
    peers = g.input('peer_scbs_libraries',
                    'Other independently purified scBS-seq libraries from the same parallel plate preparation',
                    MaterialKind.LIBRARY, source=bisulfite_source)
    pool = g.product('dna_indexed_pool',
                     'Multiplexed scBS-seq lane pool containing target and primer-derived DNA',
                     MaterialKind.LIBRARY, state=final_dna.state)
    g.react('pool_scbs_libraries','Combine purified scBS-seq libraries for lane sequencing',StepKind.POOL,
            ((final_dna,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),
            (pool,),changes_molecule=False)
    dna_submitted = g.product('dna_sequencing_pool', 'Separate multiplexed pool of 16–20 well libraries for HiSeq 2000',
                              MaterialKind.LIBRARY, state=pool.state)
    g.react('submit_dna_pool', 'Submit the methylome pool separately from the transcriptome pool',
            StepKind.GENERIC, ((pool,InputRole.TEMPLATE),(sequencer,InputRole.CONDITION)),
            (dna_submitted,), changes_molecule=False, source=bisulfite_source)
    g.declare_reviewed_scope(('submit_dna_pool',), bisulfite_source)
    g.sequence(dna_submitted,SequencingPlan(library=pool.state,acquired_roles=('Read 1','Read 2'),
               read_lengths={'Read 1':125,'Read 2':125},
               limitation=SEQUENCING_UNAVAILABLE+' The schematic represents the target class. '
               'Primer-derived products enter the same sequencing pool; their structures remain unresolved.'))
    g.annotate(Highlight('dna_pcr','Sequenced primer-derived products are not waste','The defining article reports high primer contamination and refers to SupplementaryFig3. Earlier notes describe first-primer concatemers from that figure; its exact assembly was not re-read here. The graph preserves sequenced non-genomic products without claiming a formation mechanism or physical removal.'))
    g.annotate(Highlight('rna_rt','Source/version scope for inherited RNA oligos','The cited2015G&T original prints the AC+rGrG+G form and biotin-triethyleneglycol capture primer. Its common sequences are retained locally; native2016 linker assignment remains inferred. A laterACAT reference does not override this selected cited reference.'))
    g.annotate(Highlight('dna_first_synthesis','scBS inheritance and local changes','The2016 method explicitly inherits Smallwood2014 with N6 in both primers, no first-strand biotin capture, and extra0.8×cleanup. The original5′biotin primer modification is not assumed removed merely because capture was omitted. The named iPCRTag family is not replaced by a guessed8nt canonical index.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.declare_reviewed_scope(('xt_neutralizer', 'rna_xt_quench', 'rna_xt_cleanup_selection',
                              'rna_xt_cleanup', 'rna_xt_cleanup_retained'),
                             xt_guide + '; kit-family workflow applicable by reference. '
                             'Exact study revision and scaled reagent quantities remain open.')
    return g.require_publishable()

REVIEWED=('lysate','bead_capture','separate','rt','rna_rt','tso','ispcr','rna_preamplification_polymerase','rna_preamp_pcr','rna_preamp_cleanup_selection','rna_preamp_cleanup','xt_transposome','xt_tn5','rna_tagment','xt_forward','xt_reverse','xt_polymerase','rna_index_pcr','rna_library','dna_recovery_selection','dna_recovery','bisulfite','dna_bisulfite','dna_oligo1','dna_klenow','dna_first_synthesis','dna_exoi','dna_exonuclease','dna_first_cleanup_selection','dna_first_cleanup','dna_oligo2','dna_second_synthesis','dna_extra_cleanup_selection','dna_extra_cleanup','dna_pe1','dna_ipcrtag','dna_pcr_polymerase','dna_pcr','dna_library','primer_derived_library','dna_final_beads','dna_final_cleanup','dna_final_library','peer_scbs_libraries','pool_scbs_libraries','dna_sequencing_pool')
