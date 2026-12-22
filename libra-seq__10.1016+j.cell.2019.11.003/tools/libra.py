"""Published LIBRA-seq13-base antigen branch; source-limited kit handoffs."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      panel, revcomp, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRPrimer
from page import head, info
from protocol_views import assemble_page, WorkflowSection
from seqprimers import custom, read_spec, read_spec_table
PAGE_FILE='libra.html'
SOURCE='https://doi.org/10.1016/j.cell.2019.11.003; final-version author manuscript Methods198–220; whole VOR equivalence not established'
PREFIX=revcomp(il.TRUSEQ_SMALL_RNA_RA3)
CAPTURE_TAIL='CCCATATAAGAAA'
TAG_WRITTEN=PREFIX+'N'*13+'CCCATATAAGA*A*A'
ADDITIVE_WRITTEN='CCTTGGCACCCGAGAATT*C*C'
ADDITIVE=ADDITIVE_WRITTEN.replace('*','')
ANTIGEN_BARCODES={'BG505':'CATGATTGGCTCA','CZA97':'TGTCCGGCAATAA','H1 New Caledonia':'GATCGTAATACCA'}
GUIDE='10x CG000109 Rev D (2017) V(D)J assay configuration, Protocol Steps 1.5 and 4.1; era-matched, exact study revision not established'
CITE='CITE-seq Supplementary Protocol, version 2017-07-11 (Stoeckius et al. 2017, Supplementary Protocol), ADT amplification and oligo list; website revision used by LIBRA-seq not established'
READ1_PARTIAL='CTACACGACGCTCTTCCGATCT'
SWITCH_ARM='TTTCTTATATGGG'
CDNA_REVERSE='AAGCAGTGGTATCAACGCAGAG'
PE1_P5_WRITTEN='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T'
PE1_P5=PE1_P5_WRITTEN.replace('*','')
RPI1_INDEX='CGTGAT'
RPI_3P='GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
RPI1=il.P7+RPI1_INDEX+RPI_3P
if revcomp(SWITCH_ARM)!=CAPTURE_TAIL: raise AssertionError('antigen tag tail does not pair with the bead switch arm')
if not (RPI_3P.endswith(PREFIX) and PE1_P5==il.TRUSEQ_P5_FULL and PE1_P5.endswith(READ1_PARTIAL)):
    raise AssertionError('CITE-seq ADT primers do not land on the LIBRA reporter handles')
CELL_BARCODE=Segment('cell barcode','N'*16,'cbc',placeholder=True,feature=feature('libra.cell_barcode','cell_barcode','whitelist',whitelist='10x 5′ gel-bead barcodes'))
UMI=Segment('UMI','N'*10,'umi',placeholder=True,feature=feature('libra.umi','umi','random'))
def _antigen_copy():
    return Segment('antigen identity (copy)','N'*13,'cbc',placeholder=True,
                   feature=feature('libra.antigen','feature_barcode','whitelist',whitelist=SOURCE+';13-base antigen dictionary'))
BEAD_OLIGO=Construct([Segment('partial Read 1',READ1_PARTIAL,'r1',inferred=True),CELL_BARCODE,UMI,
                      Segment('switch arm (3′ rGrGrG)',SWITCH_ARM,inferred=True,note='The bead oligo ends in three riboguanosines (rGrGrG).')],
                     name='10x 5′ gel-bead oligo (CG000109 Rev D)')
REPORTER_COPY=Construct([*BEAD_OLIGO,_antigen_copy(),Segment('small-RNA RA3 site',il.TRUSEQ_SMALL_RNA_RA3,'r2')],
                        name='Bead-copied antigen reporter')
ANTIGEN_LIBRARY=Construct([Segment('P5',il.P5,'p5',inferred=True),
                           Segment('Read 1 start (P5 oligo)',il.TRUSEQ_READ1[4:-len(READ1_PARTIAL)],'r1',inferred=True),
                           *REPORTER_COPY,
                           Segment('small-RNA read 2 arm',revcomp(RPI_3P)[len(PREFIX):],'r2',inferred=True),
                           Segment('i7 (RPI1 example)',revcomp(RPI1_INDEX),'cbc',inferred=True,
                                   feature=feature('libra.i7','sample_index','whitelist',whitelist='TruSeq Small RNA RPIx')),
                           Segment('P7 (rc)',il.P7_RC,'p7',inferred=True)],name='Antigen-barcode library')
if not (ANTIGEN_LIBRARY.top().startswith(PE1_P5) and ANTIGEN_LIBRARY.top().endswith(revcomp(RPI1))):
    raise AssertionError('antigen library ends are not the CITE-seq ADT primer ends')
ANTIGEN_READ1=custom('Read 1','TruSeq Read 1 site (inferred)',il.TRUSEQ_READ1,'standard Illumina Read 1; 10x V(D)J and CITE-seq libraries')
ANTIGEN_READ2=read_spec('Read 2',150,'Reporter insert read from the RPIx end; the authors reverse-complement it to find the cell barcode, UMI and antigen identity','extract')
INSERT_BETWEEN_ADAPTERS=sum(len(x) for x in REPORTER_COPY.segments[1:5])
def antigen_tag():
    return Construct([Segment('smallRNA-derived handle',PREFIX),
        Segment('antigen identity','N'*13,'cbc',placeholder=True,feature=feature('libra.antigen','feature_barcode','whitelist',whitelist=SOURCE+';13-base antigen dictionary')),
        Segment('beadTSO annealing sequence',CAPTURE_TAIL,note='Three PS bonds as written:CCCATATAAGA*A*A')],name='Source13-base antigen-tag pattern')


def coindexed_input():
    """Bead oligo extended across the captured antigen tag, with the tag still paired."""
    sc = Scene()
    sc.strand("reporter copy", list(REPORTER_COPY), label="INFERRED — bead strand copied across the antigen tag")
    names = ("small-RNA-derived handle", "antigen identity", "bead TSO annealing sequence")
    tag = [replace(x, name=n) for x, n in
           zip(complement_segments(REPORTER_COPY.segments[3:], suffix=""), names, strict=True)]
    if Construct(tag).top().upper() != antigen_tag().top():
        raise AssertionError("the drawn tag is not the published antigen-tag pattern")
    sc.anneal("antigen tag", tag, to="reporter copy", pair=(names[-1], REPORTER_COPY.segments[3].name),
              label="captured antigen tag (5′ amino end on the antigen)")
    sc.note("reporter copy", "Cellular BCR cDNA is indexed by the same bead oligos in this partition.")
    return sc


def duplex_state(construct, label):
    sc = Scene()
    sc.strand("top", list(construct), label=label)
    sc.anneal("bottom", complement_segments(list(construct)), to="top",
              pair=(construct.segments[0].name + "'", construct.segments[0].name))
    return sc


def cleanup(g,key,template,reagent,label,kind=K.MOLECULAR,state=None,inferred=False,action=None):
    r=g.input(key+'_reagent',reagent,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=state,inferred=inferred);waste=g.product(key+'_waste','Unretained '+key+' material',K.WASTE)
    g.react(key,action or key.replace('_',' '),S.CLEANUP,((template,R.TEMPLATE),(r,R.SELECTION)),(kept,waste))
    g.discard(waste,'Removed during this physical recovery/selection');return kept

def supplies(g,key,label,enzyme_label):
    inventory=g.input(key,label,K.MOLECULAR)
    enzyme=g.product(key+'_enzyme',enzyme_label,K.CATALYST)
    nts=g.product(key+'_nts','Copresent nucleotide class from the same actual supplies; no extra dose',K.MOLECULAR)
    buffer=g.product(key+'_buffer','Copresent buffer class; exact formulation unassembled',K.CONDITION)
    g.react(key+'_inventory','Declare copresent functional components; not physical separation or a claimed premix factory',S.GENERIC,((inventory,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
    return enzyme,nts,buffer

def conjugate_qc(g,stock,key,label):
    qc=g.product(key+'_qc',label,K.QC)
    remaining=g.product(key+'_stock','Actual conjugate stock after analytical allocations; amounts unassigned',K.MOLECULAR)
    g.react(key+'_allocate','Actual analytical aliquot allocation; no amount inferred',S.SPLIT,((stock,R.TEMPLATE),),(qc,remaining))
    g.mark_terminal(Terminal(qc.id,Disposition.QC,'Source analytical assay; not production material'))
    return remaining


def protocol_graph():
    g=ProtocolGraph('LIBRA-seq —13-base antigen/BCR branch',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','B cells for antigen-specific receptor profiling',K.BIOLOGICAL,primary=True)
    oligo=g.input('antigen_dna','5prime-amino antigen DNA pattern',K.OLIGO,state=antigen_tag(),chemical_state={'source_ends':'5prime amino modification; three source-written phosphorothioate bonds; 3prime tail retained, no unreported terminal chemistry assigned'})
    antigen=g.input('antigen','Biotinylated antigen proteins',K.BIOLOGICAL)
    linker=g.input('linkers','Actual Solulink 4FB/S-HyNic molecular reactants; kit packaging/quantities unassigned',K.MOLECULAR)
    conjugated=g.product('conjugated','Antigen–DNA conjugates',K.MOLECULAR)
    g.react('conjugate','Desalt and modify amino oligo with 4FB and antigen with S-HyNic, then combine; factory intermediates unassembled',S.CHEMICAL_CONVERSION,
        ((oligo,R.TEMPLATE),(antigen,R.ANALYTE),(linker,R.STRUCTURAL),(g.input('conjugation_environment','Source kit-directed conjugation environment; exact buffer/condition values unassembled',K.CONDITION),R.CONDITION)),(conjugated,))
    assessed=conjugate_qc(g,conjugated,'conjugate_assay','Actual BCA and NanoDrop analytical allocations; concentration/HyNic substitution assays')
    fplc=g.input('fplc_reagent','AKTA FPLC operation; actual column/mobile-phase molecular inventory unassembled, apparatus is not a reagent',K.CONDITION)
    purified=g.product('fplc_kept','FPLC-retained antigen–DNA conjugates; whole conjugation structures unassembled',K.MOLECULAR)
    excess=g.product('fplc_waste','Excess oligonucleotides in unretained FPLC fractions',K.WASTE)
    g.react('fplc','FPLC removes excess oligo',S.CLEANUP,((assessed,R.TEMPLATE),(fplc,R.CONDITION)),(purified,excess));g.discard(excess,'Unretained chromatography material')
    purified=conjugate_qc(g,purified,'silver_stain','Actual conjugate SDS-PAGE/silver-stain analytical allocation')
    pe=g.input('streptavidin_pe','Actual streptavidin–phycoerythrin protein contribution; whole source stock allocation',K.MOLECULAR)
    fluorescent=g.product('fluorescent','Fluorescent antigen–DNA complexes',K.MOLECULAR)
    g.react('fluorescent_complex','Combine at antigen:streptavidin 5:1 molar ratio; add 1/5 of the same PE stock every 20 min at 4°C',S.BINDING,
        ((purified,R.TEMPLATE),(pe,R.STRUCTURAL)),(fluorescent,))
    stained=g.product('stained','B cells stained with barcoded antigens',K.MOLECULAR)
    g.react('stain','Stain B cells with antigen complexes and markers',S.BINDING,
        ((cells,R.TEMPLATE),(fluorescent,R.STRUCTURAL),(g.input('staining_markers','Actual source phenotyping antibodies/viability dye; selected 13-base cohort marker identities qualified in Methods',K.MOLECULAR),R.STRUCTURAL)),(stained,))
    wash_buffer=g.input('wash_reagent','Actual PBS/1% BSA wash-buffer protein/carrier contribution; three source washes',K.MOLECULAR)
    washed=g.product('wash_kept','Washed antigen-stained cells',K.MOLECULAR)
    wash_waste=g.product('wash_waste','Actual wash supernatants with unbound staining material',K.WASTE)
    g.react('wash','Three physical PBS/BSA washes',S.CLEANUP,((stained,R.TEMPLATE),(wash_buffer,R.STRUCTURAL)),(washed,wash_waste));g.discard(wash_waste,'Removed wash supernatants')
    facs=g.input('facs','Antigen-positive FACS gate',K.SELECTION)
    selected=g.product('selected','Antigen-positive sorted B cells',K.MOLECULAR)
    rejected=g.product('facs_rejected','Cells not retained by antigen-positive selection',K.WASTE)
    g.react('sort','Select antigen-positive B cells',S.SELECTION,((washed,R.TEMPLATE),(facs,R.SELECTION)),(selected,rejected))
    g.discard(rejected,'Not collected in antigen-positive sorted input; no perfect binding-specificity claim')
    bead=g.input('bead','10x 5′ gel-bead oligos (TSO), cited B-cell V(D)J solution',K.OLIGO,
                 state=BEAD_OLIGO,inferred=True,source=GUIDE)
    rt,rt_nt,rt_buffer=supplies(g,'rt','Actual historical Chromium RT aggregate supplies; stock packaging and formulation unassigned','Actual reverse-transcriptase functional class')
    barcoded=g.product('barcoded','Cell-indexed BCR cDNA and antigen reporter products',K.MOLECULAR,
                       state=coindexed_input(),inferred=True,source=SOURCE+'; '+GUIDE)
    g.react('barcode','INFERRED — the bead oligo pairs with the tag tail and copies the antigen tag',S.REVERSE_TRANSCRIPTION,
        ((selected,R.TEMPLATE),(bead,R.STRUCTURAL),(rt,R.CATALYST),(rt_nt,R.STRUCTURAL),(rt_buffer,R.CONDITION)),(barcoded,))
    add=g.input('additive','Source PS-protected additive antigen primer',K.OLIGO,state=Construct([Segment('additive',ADDITIVE,note=ADDITIVE_WRITTEN)]))
    fw=g.input('cdna_fw','10x cDNA forward primer (partial Read 1)',K.OLIGO,inferred=True,source=GUIDE,
               state=Construct([Segment('partial Read 1',READ1_PARTIAL,'r1',inferred=True)]))
    rv=g.input('cdna_rv','10x cDNA reverse primer (non-poly(dT), BCR cDNA)',K.OLIGO,inferred=True,source=GUIDE,
               state=Construct([Segment('non-poly(dT) primer',CDNA_REVERSE,inferred=True)]))
    pol,pcr_nt,pcr_buffer=supplies(g,'polymerase','Actual cDNA-PCR aggregate supplies; stock packaging/formulation unassigned','Actual cDNA-PCR polymerase functional class')
    amplified=g.product('amplified','Amplified cellular/BCR and antigen products',K.MOLECULAR,
                        state=duplex_state(REPORTER_COPY,'antigen reporter amplicon'),inferred=True)
    g.react('cdna_pcr','Amplify cDNA with additive antigen primer',S.PCR,
        ((barcoded,R.TEMPLATE),(fw,R.STRUCTURAL),(rv,R.STRUCTURAL),(add,R.STRUCTURAL),(pol,R.CATALYST),(pcr_nt,R.STRUCTURAL),(pcr_buffer,R.CONDITION)),(amplified,),
        geometry=PCRGeometry.exact(
            REPORTER_COPY,PCRPrimer('10x cDNA forward primer',READ1_PARTIAL,len(READ1_PARTIAL),inferred=True),
            PCRPrimer('additive antigen primer',ADDITIVE,len(ADDITIVE)),
            statement="The additive primer (Methods) pairs with the copied small-RNA RA3 site; the 10x "
                      "forward primer (CG000109 Rev D) pairs with the partial Read 1 complement. "
                      "The non-poly(dT) reverse primer amplifies the co-present BCR cDNA."))
    spri=g.input('spri','Source SPRI size separation; initial ratio unassigned',K.SELECTION)
    bcr=g.product('bcr_fraction','Cellular/BCR cDNA fraction',K.MOLECULAR)
    tags=g.product('antigen_fraction','Antigen reporter fraction',K.MOLECULAR,
                   state=amplified.state,inferred=True)
    g.react('size_split','Retain both BCR and antigen fractions',S.SPLIT,((amplified,R.TEMPLATE),(spri,R.SELECTION)),(bcr,tags))
    bcrlib=g.product('bcr_library','BCR sequencing library',K.LIBRARY)
    g.react('bcr_handoff','Cited10xV(D)J library preparation',S.MAGIC,((bcr,R.TEMPLATE),),(bcrlib,),
        reason='Source delegates to historical B-cellV(D)J solution; exact enrichment/adapter/primer version remains unreviewed.')
    tag_fw=g.input('tag_fw','Illumina PE 1.0 P5 oligo (CITE-seq protocol, for 10x)',K.OLIGO,inferred=True,source=CITE,
                   state=Construct([Segment('PE 1.0 P5',PE1_P5,'p5',inferred=True,note=PE1_P5_WRITTEN)]))
    tag_rv=g.input('tag_rv','TruSeq Small RNA RPIx index primer (RPI1 shown)',K.OLIGO,inferred=True,source=CITE,
                   state=Construct([Segment('RPI1',RPI1,'p7',inferred=True)]))
    tag_pol,tag_nt,tag_buffer=supplies(g,'tag_supplies','Actual separate antigen-PCR aggregate supplies; historical recipe/stock packaging unassembled','Actual antigen-PCR polymerase functional class')
    tag_pcr=g.product('tag_pcr','10–12-cycle antigen PCR products',K.MOLECULAR,
                      state=duplex_state(ANTIGEN_LIBRARY,'antigen-barcode library'),inferred=True,source=CITE)
    tag_cycles=g.input('tag_cycles','10–12 cycles',K.CONDITION)
    g.react('tag_pcr_step','Add P5 and the i7 index to the antigen reporter',S.PCR,
        ((tags,R.TEMPLATE),(tag_fw,R.STRUCTURAL),(tag_rv,R.STRUCTURAL),(tag_pol,R.CATALYST),(tag_nt,R.STRUCTURAL),(tag_buffer,R.CONDITION),(tag_cycles,R.CONDITION)),(tag_pcr,),
        geometry=PCRGeometry.exact(
            REPORTER_COPY,PCRPrimer('PE 1.0 P5 oligo',PE1_P5,len(READ1_PARTIAL),inferred=True),
            PCRPrimer('RPI1',RPI1,len(PREFIX),inferred=True),
            statement="INFERRED — the Methods follow the CITE-seq protocol, whose 10x ADT PCR uses the "
                      "PE 1.0 P5 oligo and a TruSeq Small RNA RPIx primer. P5 pairs with the partial Read 1, "
                      "and RPIx pairs with the copied small-RNA handle. The study's i7 indices are not stated."))
    taglib=cleanup(g,'tag_cleanup',tag_pcr,'1.6× purification as reported','Antigen sequencing library',K.LIBRARY,
                   state=tag_pcr.state,inferred=True,action='Purify the antigen-barcode library on SPRI beads')
    for key,lib in (('bcr',bcrlib),('antigen',taglib)):
        loading=g.product(key+'_loading',('BCR' if key=='bcr' else 'Antigen-barcode')+' library portion loaded on NovaSeq 6000',K.LIBRARY,
                          state=lib.state,inferred=lib.state is not None)
        stock=g.product(key+'_stock','Untransferred '+key+' prepared library stock; amount/fate unassigned',K.LIBRARY)
        g.react(key+'_load_allocate','Take the portion loaded for sequencing',S.SPLIT,((lib,R.TEMPLATE),),(loading,stock))
        g.mark_terminal(Terminal(stock.id,Disposition.UNRESOLVED,'Untransferred library stock; no disposal inferred'))
        if key=='bcr':
            g.sequence(loading,SequencingPlan(acquired_roles=('Read 1','Read 2'),
                limitation='NovaSeq 6000 BCR library. The study follows the 10x V(D)J protocol; its revision, primer geometry and cycles are not reported.'))
        else:
            g.sequence(loading,SequencingPlan(library=ANTIGEN_LIBRARY,primers=(ANTIGEN_READ1,),
                acquired_roles=('Read 1','Read 2'),read_lengths={'Read 1':150},
                read_uses={'Read 1':'extract'},unplaced_reads=(ANTIGEN_READ2,),
                limitation='Read 2 primer and any index read are not reported. The insert spans the whole reporter, so both mates cover it.'))
    g.declare_reviewed_scope(('cells','antigen_dna','antigen','linkers','conjugated','conjugate','fplc_reagent','fplc_kept','fplc_waste','fplc',
        'streptavidin_pe','fluorescent','fluorescent_complex','stained','stain','wash_reagent','wash_kept','wash_waste','wash','facs','selected','facs_rejected','sort',
        'bead','rt','barcoded','barcode','additive','cdna_fw','cdna_rv','polymerase','amplified','cdna_pcr','spri','bcr_fraction','antigen_fraction','size_split',
        'bcr_library','bcr_handoff','tag_fw','tag_rv','tag_pcr','tag_pcr_step','tag_cycles','tag_cleanup_reagent','tag_cleanup_kept','tag_cleanup_waste','tag_cleanup'),SOURCE)
    g.declare_reviewed_scope(('conjugation_environment','conjugate_assay_qc','conjugate_assay_stock','conjugate_assay_allocate','silver_stain_qc','silver_stain_stock','silver_stain_allocate','staining_markers',
        'rt_inventory','rt_enzyme','rt_nts','rt_buffer','polymerase_inventory','polymerase_enzyme','polymerase_nts','polymerase_buffer',
        'tag_supplies','tag_supplies_inventory','tag_supplies_enzyme','tag_supplies_nts','tag_supplies_buffer',
        'bcr_loading','bcr_stock','bcr_load_allocate','antigen_loading','antigen_stock','antigen_load_allocate'),SOURCE)
    return g.require_publishable()

def render_page():
    from chemdraw import protocol_graph_panels
    from protocol_views import SequencingReadout, SourceRead
    g=protocol_graph()
    sc=Scene();sc.strand('tag',list(antigen_tag()),mod5='amino',label='13-base antigen-tag pattern')
    bcr_reads=read_spec_table(
        (read_spec('Read 1', None, 'BCR library sequence for paired contig assembly', 'include'),
         read_spec('Read 2', None, 'BCR library sequence for paired contig assembly', 'include')),
        'BCR library (10x V(D)J). Its structure follows the 10x protocol and is not drawn here.')
    readout=SequencingReadout(
        'antigen_loading',
        caption='INFERRED — antigen-barcode library with the CITE-seq ADT primer ends (RPI1 shown)',
        note='Read 1 starts at the 16-base cell barcode, then the 10-base UMI, the switch arm and the '
             'antigen identity. That interval is 52 bases with a 13-base identifier, the insert size '
             'the authors report (Supplemental Figure 6). Read 2 reads the same insert from the RPIx end. '
             'The analysis uses reverse-complemented Read 2 to find the cell barcode, UMI and antigen identity.',
        reads=(SourceRead('Read 1',150,'Cell barcode, UMI, switch arm and antigen identity, then adapter','extract'),
               SourceRead('Read 2',150,'The same insert read from the RPIx end; used for cell barcode, UMI and antigen identity','extract')),
        after_html='<h3>BCR library</h3>'+bcr_reads).render(g)
    return assemble_page(g,(head('LIBRA-seq — antigen specificity and B-cell receptors'),
        '<main class="wrap" data-protocol-complete="true"><h1>LIBRA-seq</h1>'
        '<p>DNA-barcoded antigens bind B cells. In 10x 5′ droplets the gel-bead oligo copies each bound '
        'antigen tag, so one cell barcode links the antigen counts to that cell\'s BCR sequence.</p>'
        '<p><a href="https://doi.org/10.1016/j.cell.2019.11.003">Setliff et al. (2019)</a> · '
        '<a href="01_libra_seq.html">Research note</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the bound antigen tag to the antigen-barcode library</h2>',
        '<p>The tag\'s 3′ end pairs with the bead switch arm. After cDNA amplification, SPRI separates the '
        'short reporter from BCR cDNA. Following the CITE-seq protocol, a second PCR adds P5 and a TruSeq '
        'Small RNA i7 index. The bead oligo and both PCR primer pairs come from vendor and CITE-seq '
        'documents and are drawn INFERRED.</p>',
        protocol_graph_panels(g, cls='long', collapse_precursors=True,
                              first_view=(('antigen_loading','barcoded'),)),
        readout,
        '<details><summary>Antigen-tag pattern and source limits</summary>',
        info('13-base antigen branch from the final-version author manuscript, Methods. The N90 panel used 15-base identifiers. '
             'Bead oligo: 10x CG000109 Rev D (2017), era-matched; the study\'s kit revision is not stated. '
             'Antigen PCR primers: CITE-seq Supplementary Protocol 2017-07-11; the website revision LIBRA-seq used is not stated. '
             'The BCR library follows the 10x V(D)J protocol and is not reconstructed.'),
        panel(sc.rows(),caption='Published 5′ amino tag: small-RNA-derived handle, 13-base antigen identity and the tail that pairs with the bead switch arm. The source writes the tail CCCATATAAGA*A*A (phosphorothioates).'),
        '</details>',
        '<details><summary>Full preparation, including conjugation, sorting and the BCR branch</summary>',
        WorkflowSection('Full preparation'),
        '</details></main>'))

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('Separate BCR and antigen outputs',len(g.sequencing),2)
    c('No polyA antigen tag substituted','A'*20 in antigen_tag().top(),False)
    from storage import sources_root
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.cell.2019.11.003_PMC7158953.xml.txt'
    if p.exists():
        text=''.join(p.read_text().split())
        for seq in (TAG_WRITTEN,ADDITIVE_WRITTEN,*ANTIGEN_BARCODES.values()):c('Published Methods transcription '+seq,seq in text)
    else:c.skip('Source transcription','External published article unavailable')
    c('Conjugation reactants are actual molecular supplies',g.materials['linkers'].kind,K.MOLECULAR)
    c('FPLC apparatus is not a molecular reagent',g.materials['fplc_reagent'].kind,K.CONDITION)
    c('Wash BSA remains molecular contribution',g.materials['wash_reagent'].kind,K.MOLECULAR)
    c('Actual conjugate QC is separate',g.terminals['conjugate_assay_qc'].disposition,Disposition.QC)
    c('Distinct stage-PCR supply provenance',g.producer_of('tag_supplies_enzyme').id,'tag_supplies_inventory')
    c('RT consumes actual copresent nucleotides','rt_nts' in tuple(x.material for x in g.steps['barcode'].inputs),True)
    c('Both library stock remainders retained',tuple(g.terminals[x].disposition for x in ('bcr_stock','antigen_stock')),(Disposition.UNRESOLVED,Disposition.UNRESOLVED))
    c('Publication gate',g.publication_problems(),[])
    c('Bead-to-RA3 interval equals the reported insert peaks (Supplemental Figure 6: 52 bp with 13-base, 54 bp with 15-base N90 identifiers)',
      (INSERT_BETWEEN_ADAPTERS,INSERT_BETWEEN_ADAPTERS+2),(52,54))
    c('Antigen PCR product reaches the sequenced library unchanged',
      g.materials['antigen_loading'].state is g.materials['tag_pcr'].state,True)
    for name,path,seqs in (('CG000109 Rev D','scg_CG000109_AssayConfiguration_VDJ_RevD.pdf.txt',
                            (READ1_PARTIAL+'-'+'N'*16+'-'+'N'*10+'-TTTCTTATATrGrGrG',CDNA_REVERSE)),
                           ('CITE-seq protocol 2017-07-11','nmeth.4380_41592_2017_BFnmeth4380_MOESM3_ESM.pdf.txt',
                            (PE1_P5_WRITTEN,RPI1,'Version:2017-07-11'))):
        q=p.with_name(path)
        if q.exists():
            text=''.join(q.read_text().split())
            c(name+' transcription',[x in text for x in seqs],[True]*len(seqs))
        else:c.skip(name+' transcription','external source unavailable')
    from presentation_audit import sequencing_end_problems
    c('Open readout ends match the visible production route',sequencing_end_problems(render_page()),[])
    c('Public complete marker','data-protocol-complete="true"' in render_page(),True)
    c.report(exit_on_fail=True)
