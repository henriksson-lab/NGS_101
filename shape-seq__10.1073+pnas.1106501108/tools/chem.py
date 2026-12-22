"""Protocol-owned source, oligos, molecular workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Segment, Scene, feature, revcomp
import illumina as il
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import InputRole as I, MaterialKind as M, ProtocolGraph, SequencingPlan, StepKind as K, Terminal, Disposition, DetailView
from protocol_model import role
import seqprimers as sp


# SI p.1 prints the 58-nt A_adapter_t; P5 and the Read 1 site share ACAC, present once.
# (Model correction 2026-10-17: the earlier il.P5 + il.TRUSEQ_READ1 duplicated it, 62 nt.)
SHAPE_A_T = il.P5 + il.TRUSEQ_READ1[4:]

SHAPE_A_B = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG"
SHAPE_PE_READ2 = il.PE_READ2_PRIMER

# SI Table S1: every bar-coded RNA ends 5'-...GGAUCC-[4-nt bar code]-AAAUCGGGCUUCGGUCCGGUUC-3';
# Fig. S1 calls this 3'-terminal hairpin the RT primer binding site, and the RT primer
# extends straight into the bar code.  INFERRED: the target-specific RT-primer 3' region is
# the full complement of that 22-nt site (the RT primer itself is not printed).
RNA_RT_SITE = "AAAUCGGGCUUCGGUCCGGUUC"
SHAPE_RT_PRIMER = revcomp(RNA_RT_SITE.replace("U", "T"))

# INFERRED PCR primers (2026-12-20 standard-chemistry rule): A_adapter_t is Illumina
# PE PCR Primer 1.0 and A_adapter_b is the reverse complement of PE PCR Primer 2.0.
assert SHAPE_A_T == il.TRUSEQ_P5_FULL
assert revcomp(il.PE_PCR_PRIMER_2) == SHAPE_A_B

# SI p.1: RT primers carry a 5' handle RRRY for (+) and YYYR for (-) reactions; an inline
# degenerate condition tag read first in Read 1, not a designed whitelist barcode.
SHAPE_HANDLE_FEATURE = feature("shape_treatment_handle", "inline_barcode", "degenerate",
                               note="RRRY = 1M7-treated (+); YYYR = solvent control (-)")

SHAPE_RNA_FEATURE = feature("shape_rna_identity", "feature_barcode", "degenerate",
                            note="Four-nucleotide degenerate RNA barcode generated via DNA template primers; selected wild-type RNase P transcripts carry assay-cassette barcodes")

SHAPE_FINAL_LIBRARY = Construct((
    Segment("P5", il.P5, "p5"),
    Segment("A_adapter_t / Read 1 site remainder", SHAPE_A_T[len(il.P5):], "r1"),
    Segment("plus/minus handle", "RRRY", "cbc", placeholder=True,
            feature=SHAPE_HANDLE_FEATURE),
    # SI Fig. S1 / Table S1: the 3' structure cassette ends 5'-linker hairpin-[4-nt bar
    # code]-RT primer binding site-3'.  The RT primer therefore extends straight into
    # the bar code, so the bar code sits next to the RT primer (Read 1 end), and the
    # SHAPE stop lies at the opposite, A_adapter_b-ligated end (main text: the two
    # pieces of information "are on opposite ends of the cDNA molecules").
    Segment("INFERRED RT-primer 3′ region (complement of the cassette RT site)", SHAPE_RT_PRIMER, inferred=True),
    role("cDNA of RNA identity barcode", tag="cbc", length_bp=4,
         molecular_feature=SHAPE_RNA_FEATURE),
    role("cDNA of 3-prime linker hairpin"),
    role("cDNA ending before the SHAPE-modified nucleotide"),
    Segment("A_adapter_b sequencing arm", SHAPE_A_B[:-len(il.P7_RC)], "r2"),
    Segment("P7 reverse complement", il.P7_RC, "p7"),
), name="SHAPE-Seq v1 library")


TITLE = 'SHAPE-Seq — multiplexed RNA flexibility probing'
NOTES = '01_shape_seq.html'
SOURCE = 'Lucks et al., PNAS (2011), <a href="https://doi.org/10.1073/pnas.1106501108">doi:10.1073/pnas.1106501108</a>.'
SUMMARY = ('In the selected treated channel, Read 1 identifies the treatment and RNA, '
           'and Read 2 locates the reverse-transcription stop. The opening RNA already '
           'carries the transcribed identity barcode and the adducts from earlier SHAPE treatment.')
CAVEAT = 'Selected 1M7-treated channel of the barcoded wild-type B. subtilis RNase P specificity-domain experiment. The study also included an unbarcoded wild-type transcript in this pool. The physical solvent-control allocation is shown, with its downstream processing and eventual pooling timing outside this selected branch. The RT enzyme remains unassigned. The target-specific RT-primer region is inferred as the complement of the Table S1 cassette 3′ end, and the PCR primers as the Illumina PE 1.0/2.0 primers that match the printed adapters. The adapter 5′ phosphate is inferred from the ligase substrate requirement. Native original RNA/adducts, RNA hydrolysates, blocked adapter and DNA daughters remain distinct populations.'
FINAL_LIBRARY = SHAPE_FINAL_LIBRARY
FINAL_CAPTION = 'Source-exact v1 adapter arms flank a target-specific RT product. Read 1 begins with the four-base treatment handle, then the RT primer and the cDNA copy of the 3′-cassette RNA bar code; Read 2 starts at the A_adapter_b ligation junction and locates the SHAPE-dependent RT stop. Model correction (2026-10-17): an earlier version drew the RNA bar code beside A_adapter_b; SI Fig. S1/Table S1 place it between the 3′ linker and the RT-primer binding site. The RT-primer region is inferred as the complement of the Table S1 cassette RT site. Original adapter C3 is not copied into daughter DNA. The cited Kozarewa method prints its own adapter_b beginning GATC and a phosphorothioate-marked adapter_t; the defining SHAPE SI instead prints AGATC and leaves that RT-tail modification unmarked. This page uses SHAPE-specific oligos and does not transfer predecessor modifications.'
SEQ_PRIMERS = (
    sp.TRUSEQ['R1'],
    sp.custom('Read 2', 'Illumina PE Read 2', SHAPE_PE_READ2,
              'Illumina 11 January 2011 adapter and sequencing-primer letter, p. 6'),
)
READ_LENGTHS = {'Read 1': 50, 'Read 2': 50}
SEQUENCING_INTRO = ''
SEQUENCING_ENDING = 'The defining method amplified the library for 9 or 12 PCR cycles (SI; the main text reports nine) with primers binding the Illumina adapter sequences (bases not printed), followed by AMPure cleanup without size selection, and used 2×50-cycle paired-end sequencing on a Genome Analyzer IIx. Handle binning, handle/adapter trimming, unique zero-mismatch alignment and stop counting are computational operations, not physical separation.'
SEQUENCING_UNAVAILABLE = ''

def oligos():
    return (f'A_adapter_t / PE_forward — 5′-{SHAPE_A_T}-3′', f'INFERRED RT-primer 3′ region — 5′-{SHAPE_RT_PRIMER}-3′ (complement of the Table S1 cassette 3′ end)', f'A_adapter_b — 5′-{SHAPE_A_B}/3SpC3/-3′ (5′ phosphorylation is inferred for ligation, not printed in the SHAPE-Seq SI)', 'treated RT primer pattern — 5′-[A_adapter_t]-RRRY-[target-specific RT primer]-3′', 'control RT primer pattern — 5′-[A_adapter_t]-YYYR-[target-specific RT primer]-3′')

def rt_parts():
    return [Segment('A_adapter_t tail',SHAPE_A_T),
            Segment('treated handle','RRRY',placeholder=True,feature=SHAPE_HANDLE_FEATURE),
            Segment('INFERRED RT-primer 3′ region (complement of Table S1 cassette 3′ end)',SHAPE_RT_PRIMER,inferred=True)]


def cdna_parts():
    return [*rt_parts(), role('DNA copy of RNA identity barcode',length_bp=4,molecular_feature=SHAPE_RNA_FEATURE),
            role('DNA copy of 3-prime linker hairpin'),
            role('DNA extension ending at RT stop; exact coordinate unassigned')]


def adapter_state():
    sc=Scene();sc.strand('adapter',[Segment('A_adapter_b',SHAPE_A_B)],mod3='C3 spacer',label='native ssDNA adapter; terminal C3 is nonnucleotide')
    sc.ligation_end('adapter', 'A_adapter_b', kind='single-strand', polarity='5-prime',
                    owner='adapter', text='inferred 5′ phosphate')
    return sc


def native(stage, daughter=None):
    sc=Scene()
    if stage in ('rna','modified','rt'):
        sc.strand('original_RNA',[role('RNA target; physical ribonucleotides'),role('RNA 3-prime linker hairpin'),role('transcribed RNA identity barcode',length_bp=4,molecular_feature=SHAPE_RNA_FEATURE),Segment('RNA RT-primer binding site (Table S1)',RNA_RT_SITE)],label='original RNA; 1M7 2′-O-adducts are substituents, not extra nucleotides' if stage!='rna' else 'folded wild-type RNase P RNA with assay cassette')
    else:
        sc.strand('RNA_hydrolysates',[role('original RNA alkaline hydrolysis products; adduct chemical fate and physical recovery unresolved')],label='RNA chemical degradation does not itself discard material')
    if stage not in ('rna','modified'):
        parts=cdna_parts()
        if stage in ('ligated','library'):parts += [Segment('ligated A_adapter_b',SHAPE_A_B)]
        sc.strand('native_cDNA',parts,mod3='C3 spacer on original adapter' if stage in ('ligated','library') else 'OH',label='actual native single-stranded DNA; RNA adducts not copied')
        if stage == 'hydrolysed':
            sc.ligation_end('native_cDNA', parts[-1].name, kind='single-strand',
                            polarity='3-prime', owner='substrate', text='3′ hydroxyl')
        if stage in ('ligated','library'):
            sc.junction('native_cDNA','DNA extension ending at RT stop; exact coordinate unassigned','ligated A_adapter_b','3′ DNA–5′ adapter junction with inferred reactive phosphate')
            sc.strand('unligated_DNA',cdna_parts(),label='possible original unligated stop cDNA; recovery unresolved')
            sc.strand('residual_adapter',[Segment('possible free native A_adapter_b',SHAPE_A_B)],mod3='C3 spacer',label='possible free blocked adapter and off-products; cleanup not class-pure')
        sc.strand('residual_RT_primer',rt_parts(),label='possible original unextended primer; recovery unresolved')
        if stage=='library':
            sc.strand('PCR_daughters',list(daughter),label='INFERRED — PE 1.0/2.0 DNA daughter; native adapter C3 is not copied into DNA')
            sc.strand('PCR_residuals',[role('possible original PCR primers and off-target DNA; class-specific recovery unresolved')])
    return sc


def compatible_pe_copies(retained):
    strand = retained.strands['native_cDNA']
    native = Construct(strand.segs, name='Retained adapter-ligated cDNA')
    first = PrimerExtension(
        native,
        Construct([Segment('PE PCR Primer 2.0', il.PE_PCR_PRIMER_2, inferred=True)],
                  name='Candidate PE PCR Primer 2.0'),
        len(il.PE_PCR_PRIMER_2), 'Candidate PE PCR Primer 2.0 pairs to A_adapter_b.',
        template_mod3=strand.mod3,
    )
    second = PrimerExtension(
        first.product('Candidate PE 2.0 first copy'),
        Construct([Segment('PE PCR Primer 1.0', il.TRUSEQ_P5_FULL, inferred=True)],
                  name='Candidate PE PCR Primer 1.0'),
        len(il.TRUSEQ_P5_FULL), 'Candidate PE PCR Primer 1.0 pairs to copied A_adapter_t.',
    )
    return first, second


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
    def clean(i,l,x):
        reagent=inp(i+'_selection',l,M.SELECTION)
        y=g.product(i+'_out',l+' retained mixture',x.kind,state=x.state)
        w=g.product(i+'_waste',l+' nonretained fraction',M.WASTE)
        g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(reagent,I.SELECTION)),(y,w))
        g.discard(w,'Physical separation; exact hydrolysate/primer/adapter/off-product recovery is unresolved.')
        return y
    pool=g.input('rna_pool','folded barcoded wild-type RNase P transcripts',M.BIOLOGICAL,state=native('rna'),primary=True)
    plus=g.product('plus_aliquot','physical RNA aliquot for 1M7 treatment',M.MOLECULAR,state=native('rna'))
    minus=g.product('minus_aliquot','physical RNA aliquot for independent solvent control',M.MOLECULAR,state=native('rna'))
    g.react('split_channels','Split folded RNA into treated and control aliquots',K.SPLIT,((pool,I.TEMPLATE),),(plus,minus))
    g.mark_terminal(Terminal(minus.id,Disposition.UNRESOLVED,'Solvent channel uses YYYR and independent RT/ligation; downstream processing and eventual pooling timing outside selected treated-channel graph. This is not physical discard.'))
    condition=inp('one_m7','source 1M7 modification condition')
    modified=g.product('modified_rna','1M7-modified RNA mixture',M.MOLECULAR,state=native('modified'))
    g.react('modify','Acylate flexible original RNA 2′ hydroxyls',K.CHEMICAL_CONVERSION,((plus,I.TEMPLATE),(condition,I.CONDITION)),(modified,))
    recovery=inp('modified_recovery','source recovered modified RNA; detailed recovery chemistry not reconstructed')
    recovered=g.product('recovered_rna','recovered modified RNA',M.MOLECULAR,state=modified.state)
    unrecovered=g.product('modification_recovery_remainder','Remainder of the modification mixture',
                          M.MOLECULAR)
    g.react('recover_modified','Recover modified RNA before RT',K.CLEANUP,
            ((modified,I.TEMPLATE),(recovery,I.CONDITION)),(recovered,unrecovered),
            changes_molecule=False)
    g.mark_terminal(Terminal(unrecovered.id,Disposition.UNRESOLVED,
                             'The SI does not identify the recovery route or composition and fate of the remainder.'))
    te=inp('recovery_te','Source half-strength TE resuspension buffer')
    resuspended=g.product('resuspended_rna','Recovered modified RNA in half-strength TE',
                          M.MOLECULAR,state=recovered.state)
    g.react('resuspend_modified','Resuspend recovered RNA before reverse transcription',K.GENERIC,
            ((recovered,I.TEMPLATE),(te,I.CONDITION)),(resuspended,),changes_molecule=False)
    heat=inp('pre_rt_heat','Source 95 °C pre-annealing heat step')
    heated=g.product('heated_rna','Recovered RNA after the pre-annealing heat step',
                     M.MOLECULAR,state=resuspended.state)
    g.react('heat_before_rt','Heat before RT primer annealing',K.THERMAL_TREATMENT,
            ((resuspended,I.TEMPLATE),(heat,I.CONDITION)),(heated,),changes_molecule=False)
    prim=Scene();prim.strand('primer',rt_parts(),label='INFERRED — treated RT primer: A_adapter_t, RRRY handle and cassette-complementary 3′ region')
    rp=inp('rt_primer','A_adapter_t–RRRY–target-specific DNA RT primer',M.OLIGO,prim)
    rt=inp('rt_enzyme','RT catalyst from cited Mortimer procedure; identity unassigned in inspected SHAPE SI',M.CATALYST)
    cond=inp('rt_condition','Source primer-extension condition; cited procedure remains deferred')
    cdna=g.product('stop_cdna','RNA plus native primer-extended DNA mixture',M.MOLECULAR,state=native('rt'))
    g.react('reverse_transcribe','Extend actual handle-tailed primer to RNA stops',K.REVERSE_TRANSCRIPTION,((heated,I.TEMPLATE),(rp,I.STRUCTURAL),(rt,I.CATALYST),(cond,I.CONDITION)),(cdna,))
    naoh=inp('naoh','source NaOH/heat RNA hydrolysis')
    hydro=g.product('hydrolysed','native ssDNA plus original RNA hydrolysis products',M.MOLECULAR,state=native('hydrolysed'))
    g.react('hydrolyse','Chemically hydrolyse RNA without asserting physical removal',K.CHEMICAL_CONVERSION,((cdna,I.TEMPLATE),(naoh,I.CONDITION)),(hydro,))
    x=clean('cdna_precipitation','Ethanol precipitation after RNA hydrolysis',hydro)
    ad=inp('adapter','source A_adapter_b with 3′ C3 spacer and inferred reactive 5′ phosphate',M.ADAPTER,adapter_state())
    lig=inp('circligase','CircLigase ssDNA ligase; source ligation condition',M.CATALYST)
    adapted=g.product('adapted','native adapter-ligated ssDNA mixture',M.MOLECULAR,state=native('ligated'))
    g.react('ligate','Intermolecular ssDNA adapter ligation, not cDNA circularization',K.LIGATION,((x,I.TEMPLATE),(ad,I.STRUCTURAL),(lig,I.CATALYST)),(adapted,),geometry=AdapterLigationGeometry.known(
        'single-strand', x.state, ad.state,
        statement='The cDNA 3′ hydroxyl joins the inferred adapter 5′ phosphate. The defining SI prints the adapter bases and distal 3′ C3 spacer.'))
    heat=inp('ligation_stop_condition','source heat stop')
    stopped=g.product('ligation_stopped','heat-stopped ligation mixture',M.MOLECULAR,state=adapted.state)
    g.react('stop_ligation','Stop ligation by heat',K.THERMAL_TREATMENT,((adapted,I.TEMPLATE),(heat,I.CONDITION)),(stopped,),changes_molecule=False)
    x=clean('ligation_precipitation','Ethanol precipitation after ligation',stopped)
    x=clean('adapter_cleanup','AMPure XP removal of excess adapter',x)
    f=g.input('pcr_forward','INFERRED Illumina PE PCR Primer 1.0 (= A_adapter_t)',M.OLIGO,inferred=True,
              state=Construct([Segment('PE PCR Primer 1.0', il.TRUSEQ_P5_FULL, inferred=True)]))
    r=g.input('pcr_reverse','INFERRED Illumina PE PCR Primer 2.0 (complement of A_adapter_b)',M.OLIGO,inferred=True,
              state=Construct([Segment('PE PCR Primer 2.0', il.PE_PCR_PRIMER_2, inferred=True)]))
    pol=inp('pcr_catalyst','PCR catalyst; identity deferred to cited procedure',M.CATALYST)
    first_copy, second_copy = compatible_pe_copies(x.state)
    library=g.product('library','amplified DNA and native residual mixture',M.LIBRARY,
                      state=native('library', second_copy.product('Candidate SHAPE paired-end daughter')))
    g.react('library_pcr','Amplify ligated ssDNA in the reported 9- or 12-cycle preparations',K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST)),(library,),geometry=StrandPCRGeometry(x.state,(PCRStrandContact('native_cDNA','pcr_reverse',r.state,len(il.PE_PCR_PRIMER_2)),),'INFERRED — PE PCR Primer 2.0 pairs along A_adapter_b on the ligated ssDNA; PE PCR Primer 1.0 (identical to A_adapter_t) pairs on that copy. The SI does not print the PCR primers.'))
    g.annotate(DetailView('library_pcr', 'INFERRED — candidate PE 2.0 contact',
                          first_copy.statement, state=first_copy))
    g.annotate(DetailView('library_pcr', 'INFERRED — candidate PE 1.0 contact on the selected daughter',
                          second_copy.statement, state=second_copy))
    candidate = tuple(second_copy.product('Candidate SHAPE paired-end daughter'))
    g.annotate(DetailView(
        'library_pcr', 'INFERRED — candidate copied library duplex',
        'The verified candidate contacts act successively on the source adapter-bearing cDNA. '
        'The resulting representative product retains the RRRY handle and the symbolic stop '
        'interval. The source does not print this primer pair; the standard PE primers match its adapters.',
        state=Scene.duplex(list(candidate),
                           unpaired=tuple(part.name + "'" for part in candidate if part.is_role_token()),
                           label='Conditional paired-end library product'),
    ))
    x=clean('library_cleanup','AMPure XP post-PCR cleanup; no size selection',library)
    assay = g.product('bioanalyzer_aliquot', 'Analytical library sample for Bioanalyzer 2100',
                      M.QC, state=x.state)
    sequencing = g.product('sequencing_library', 'Retained library for paired-end sequencing',
                           M.LIBRARY, state=x.state)
    g.react('allocate_library_qc', 'Allocate an analytical library sample for Bioanalyzer QC',
            K.SPLIT, ((x, I.TEMPLATE),), (assay, sequencing))
    finishing_source = "Lucks et al. 2011, Supplementary Information, library preparation and sequencing"
    bioanalyzer = g.input('bioanalyzer_2100','Agilent Bioanalyzer 2100', M.CONDITION,
                          source=finishing_source)
    measured = g.product('measured_library_qc','Measured analytical library size profile',M.QC,
                         state=assay.state)
    g.react('measure_library_qc','Measure the analytical library size profile',K.GENERIC,
            ((assay,I.TEMPLATE),(bioanalyzer,I.CONDITION)),(measured,),
            changes_molecule=False,source=finishing_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Analytical material outside the production library.'))
    platform = g.input('analyzer_iix','Illumina Genome Analyzer IIx',M.CONDITION,
                       source=finishing_source)
    loaded = g.product('loaded_library','Retained SHAPE library presented for sequencing',
                       M.LIBRARY,state=sequencing.state)
    g.react('load_library','Present the retained library for paired-end acquisition',K.GENERIC,
            ((sequencing,I.TEMPLATE),(platform,I.CONDITION)),(loaded,),
            changes_molecule=False,source=finishing_source)
    g.declare_reviewed_scope((bioanalyzer.id,'measure_library_qc',platform.id,'load_library',loaded.id),
                             finishing_source)
    g.sequence(loaded, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), read_lengths=READ_LENGTHS,
        limitation='Component/read-site reference from published adapter arms. '
                   'PCR primers are inferred Illumina PE 1.0/2.0; treated/control pooling remains unresolved. '
                   + SEQUENCING_ENDING,
    ))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()

REVIEWED=('rna_pool','split_channels','one_m7','modify','modified_recovery','recover_modified','recovery_te','resuspend_modified','pre_rt_heat','heat_before_rt','rt_primer','rt_enzyme','rt_condition','reverse_transcribe','naoh','hydrolyse','cdna_precipitation_selection','cdna_precipitation','adapter','circligase','ligate','ligation_stop_condition','stop_ligation','ligation_precipitation_selection','ligation_precipitation','adapter_cleanup_selection','adapter_cleanup','pcr_forward','pcr_reverse','pcr_catalyst','library_pcr','library_cleanup_selection','library_cleanup','library_cleanup_out','allocate_library_qc','sequencing_library')
