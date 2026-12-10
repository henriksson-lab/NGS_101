from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P7_RC, TRIM_SEEN_IN_READ1, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition

def unknown_scene(label='Unassembled whole molecular product'):
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)],label=label);return sc

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC):
    y=g.product(key+'_product',label+'; whole molecular identities/junctions unassembled',K.MOLECULAR)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    if kind == S.GENERIC:
        kw['changes_molecule'] = False
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),condition(g,key+'_condition',label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned'):
    y=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder_label));return y
def qc(g,key,label,x):
    a=g.product(key+'_analytical',label,K.QC,state=x.state);k=g.product(key+'_kept','Retained production stock',K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,k));g.mark_terminal(Terminal(a.id,Disposition.QC,'Analytical aliquot not returned; amount unassigned.'));return k
TITLE='inCITE-seq: selected nuclear protein and RNA libraries'
AUTHORITY='Chung et al., Nature Methods (2021), version of record DOI 10.1038/s41592-021-01278-1, Methods, selected HeLa nuclei and independent GEX, HTO and ADT library production.'
def vendor_gex_index_contacts():
    """Reference contacts from the v3 Rev A appendix, pp. 54–55."""
    bead_arm = TRUSEQ_READ1[-22:]
    si_arm = TRUSEQ_READ1[:24]
    adaptor_arm = TRIM_SEEN_IN_READ1 + 'C'
    reference = Construct([
        Segment('reference bead-derived arm', bead_arm, inferred=True),
        Segment('unassigned transcript-derived interval', 'N' * 24, placeholder=True),
        Segment('reference ligated adapter arm', adaptor_arm, inferred=True),
    ], name='Rev A reference GEX duplex')
    return PCRGeometry.exact(
        reference,
        PCRPrimer('reference SI partial Read 1 arm', si_arm, 13),
        PCRPrimer('reference i7 partial Read 2 arm', TRUSEQ_READ2[:21], 21),
        statement='Rev A shows a 13-base SI contact and 21-base i7 contact on opposing strands. '
                  'The actual study lot, primer occupancy and index member remain open.',
    )


def gex_reference(insert):
    """Conditional Rev A library with the retained transcript window."""
    return Scene.duplex([
        Segment('P5', P5, 'p5', inferred=True),
        Segment('TruSeq Read 1 handle', TRUSEQ_READ1[4:], 'r1', inferred=True),
        Segment('Nucleus barcode', 'N' * 16, 'cbc', placeholder=True,
                feature=feature('incite.cell', 'cell_barcode', 'unknown')),
        Segment('UMI', 'N' * 12, 'umi', placeholder=True,
                feature=feature('incite.umi', 'umi', 'random')),
        Segment('Guide oligo(dT) tract and anchor', 'T' * 30 + 'VN', placeholder=True, inferred=True),
        insert,
        Segment('TruSeq Read 2 reverse complement', revcomp(TRUSEQ_READ2), 'r2', inferred=True),
        Segment('i7 sample index', 'N' * 8, 'cbc', placeholder=True,
                feature=feature('incite.gex_i7', 'sample_index', 'unknown')),
        Segment('P7 reverse complement', P7_RC, 'p7', inferred=True),
    ], label='INFERRED — Rev A GEX library with retained transcript-derived interval')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('hela_cells','SourceHeLa sample forselectednuclearp65/HTO/RNAlibrary branch; priorculture/stimulationoutsideboundary',K.BIOLOGICAL,primary=True)
    x=opaque(g,'nucleus_extract','Source2mlEZlysis/RNaseinhibitor,24dounceA+24B/add3ml/ice5min/500g5min4C;5mlrepeatlysis/ice/pellet;1mlPBS3mMMg/RNaseinhibitor/35umfilter',x,(add(g,'extraction_preparation','SourceactualEZlysis/nucleuspreparationstocks; wholeformulation/physicalsubfractionsunassembled'),))
    x=opaque(g,'fix_permeabilize','Source3ml1.33percentFA-NTstock addedto1mlnuclei,10min4Crocking',x,(condition(g,'fa_nt','Source1.33percentformaldehyde/.2percentNP40/.1percentTween/3ulglacialaceticacid stockdescriptor; no silently substituted finalconcentrations'),),S.CROSS_LINKING)
    x=opaque(g,'quench','Source3ul1Mglycine then20umfilter',x,(condition(g,'glycine','Sourceactual3ul1Mglycine, notborrowed125mM'),),S.QUENCHING)
    x=cleanup(g,'fix_pellet','Source850g5min4C pellet/resuspend500ulblockingbuffer',x)
    x=opaque(g,'block','Source500uloptimizedblockingbuffer15min4Crocking',x,(add(g,'block_stock','Sourceactualprepared500ulblockingstock,co-present1percentBSA/FcX1:100/dextransulfate.05percent/Tween.2percent/RNaseinhibitor/PBS; noextraBSAaddition',chemical_state={'co_present_carriers':'Source1percentBSAandFcX inoneactualblockingbufferaddition'}),))
    x=cleanup(g,'block_pellet','Sourcepelletbeforefreshstainingstock',x)
    x=opaque(g,'stain','Source200ulblockingbuffer withp65TotalSeq-A1:400 andnucleushash1:200,1h4Crocking',x,(add(g,'p65_antibody_tag','Sourcep65DNA-conjugatedTotalSeq-Aformatantibody; completeprotein/DNA/linker/featurebarcodeorderingsunassembled'),add(g,'nucleus_hash','Sourcesample-specificBioLegend682213/682215 nucleus-hashingDNA-antibodypreparation; tagvalue/fullorderingunassembled'),add(g,'stain_buffer_stock','Sourceactualfresh200uloptimizedblockingstock includes1percentBSA/FcX/dextransulfate/Tween/RNaseinhibitor; notanotherdoseintotheearlier500ulstock',chemical_state={'co_present_carriers':'Source1percentBSA/FcXcopresentinfreshstainingbuffer'})),S.BINDING)
    x=cleanup(g,'stain_wash','Source2x500ul.2percentPBST+RNaseinhibitor/5min/re-pellet',x)
    x=opaque(g,'resuspend','Source300ulPBS for10X thenPBS3mMMg/10umfilter/count; flowcytometrysecondary/DAPIbranchNOTincluded',x,(condition(g,'resuspend_buffer','SourcePBS/Mg/RNasehandling'),),S.GENERIC)
    own=aliquot(g,'nucleus_load','Source10000selectedstainedhashednuclei foroneHeLav3channel',x)
    other=g.input('other_hashed_nuclei','Actual10000other-treatmentstainedhashedHeLanuclei fromseparatepreparation, notcopyofselectedsample; upstreamstockallocationunassembled',K.BIOLOGICAL,primary=True)
    hashtag_source = (
        'Published inCITE-seq Methods and BioLegend TotalSeq-A Hashtags catalogue entries '
        '682213 and 682215 (barcodes 0455 and 0456)'
    )
    hashtag_view = Scene()
    for catalogue_number, barcode in (('682213', 'ATGATGAACAGCCAG'),
                                      ('682215', 'CTCGAACGCTTATCG')):
        barcode_feature = feature('incite_hto_' + catalogue_number, 'sample_index', 'fixed',
                                  note='Nucleus hashtag; assignment to treatment unverified')
        hashtag_view.strand(
            'hashtag ' + catalogue_number,
            [Segment('Source-known hashtag barcode', barcode, feature=barcode_feature)],
            label='Barcode region on catalogued antibody ' + catalogue_number,
        )
    pool = g.product('nucleus_pool', 'Source one-channel pool of two hashed HeLa nucleus preparations',
                     K.MOLECULAR, state=hashtag_view, source=hashtag_source)
    g.react('pool_nuclei', 'Pool the two independently hashed HeLa nucleus preparations',
            S.POOL, ((own,R.TEMPLATE),(other,R.TEMPLATE)), (pool,), source=hashtag_source)
    g.declare_reviewed_scope(('pool_nuclei',), hashtag_source)
    x = pool
    x=opaque(g,'gem','SourceChromium3primev3GEM;53C45minreversecrosslink/RNARTandDNA-tagcopyingthen85C5min;GEMrecovery',x,(add(g,'gem_preparation','Sourceactualhistorical3primev3beads/RT/structuralnucleotidesandothermolecularstocks; fullformulation/oligosunassembled'),))
    x=opaque(g,'cdna_amp','Sourcev3cDNAamplificationwithHTOadditive.1uM/ADTadditive.2uM',x,(add(g,'amp_preparation','Sourcev3amplificationpreparedstock+HTO/ADTadditiveprimers; fullenzyme/NT/wholeprimersunassembled'),))
    insert = Segment('Host transcript-derived cDNA window', 'X' * 24, placeholder=True)
    wta_view = Scene.duplex([insert], label='Selected amplified transcript-derived interval')
    wta=g.product('wta_beads','Source.6xSPRIbead-boundWTAenrichedfraction; purityunassigned',
                  K.MOLECULAR,state=wta_view)
    tags=g.product('tag_supernatant','SourcesupernatantHTO/ADT-derivedDNAcopyenrichedfraction; purityunassigned',K.MOLECULAR)
    g.react('size_split','Source.6xSPRI5minRT physicalbeads/supernatant separation',S.SPLIT,((x,R.TEMPLATE),condition(g,'size_conditions','SourceSPRIselect')), (wta,tags))
    wta=cleanup(g,'wta_wash','SourceWTAbeads2x80percentethanol/elute40ulEB',wta)
    a=g.product('wta_ten_ul','Source10ulof40ulWTAforGEXconstruction',K.MOLECULAR,state=wta.state);r=g.product('wta_thirty_ul','Source30ulWTAstockremaining',K.MOLECULAR);g.react('wta_aliquot','ActualWTA10of40ulaliquot',S.SPLIT,((wta,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'UntransferredWTAstock.'))
    guide = '10x Genomics CG000183 Rev A, Chromium Single Cell 3′ v3, steps 3.1–3.6'
    end_mix = g.input('gex_fragmentation_mix', 'v3 fragmentation and end-conditioning mix',
                      K.CATALYST, source=guide)
    precursor = dA_tailed_scene(EndPreparedDuplex(Construct([insert])),
                               label='Representative 3′ dA-tailed GEX duplex')
    tailed = g.product('gex_tailed', 'Fragmented and end-conditioned GEX cDNA',
                       K.MOLECULAR, state=precursor, inferred=True)
    g.react('gex_library', 'INFERRED — fragment, repair and dA-tail the selected WTA aliquot',
            S.FRAGMENTATION, ((a,R.TEMPLATE),(end_mix,R.CATALYST)),(tailed,),source=guide)
    pre_ligation = cleanup(g,'gex_preligation_clean','v3 double-sided SPRIselect before adaptor ligation',tailed)
    adapter_view = unknown_scene('v3 Adaptor Oligos; precise stock strands unassigned')
    adapter = g.input('gex_adaptor','v3 Adaptor Oligos',K.ADAPTER,state=adapter_view,source=guide)
    ligase = g.input('gex_ligase','v3 ligation mix catalyst',K.CATALYST,source=guide)
    ligated_view = Scene.duplex([
        Segment('Adapter-bearing end interval one', 'XXX...XXX', placeholder=True),
        insert,
        Segment('Adapter-bearing end interval two', 'XXX...XXX', placeholder=True),
    ], label='INFERRED — adapter-bearing GEX precursor')
    ligated = g.product('gex_ligated','Adapter-bearing GEX library precursor',
                        K.MOLECULAR,state=ligated_view,inferred=True)
    g.react('gex_adapter_ligation','INFERRED — ligate v3 library adapters to prepared GEX cDNA',
            S.LIGATION,((pre_ligation,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'Rev A gives dA-tailed substrate and supplies Adaptor Oligos. The exact study '
                'adaptor order and sealed junctions remain open.',precursor,adapter_view),
            source=guide)
    cleaned = cleanup(g,'gex_ligation_clean','v3 SPRIselect after adapter ligation',ligated)
    reference = vendor_gex_index_contacts()
    g.annotate(DetailView(cleaned.id, 'INFERRED — reference v3 gene-expression indexing contacts',
                          reference.statement, state=reference.rows()))
    si = g.input('gex_si','v3 SI Primer; complete historical order unassigned',K.OLIGO,source=guide)
    i7 = g.input('gex_i7','v3 Chromium i7 Sample Index; study assignment unverified',K.OLIGO,source=guide)
    enzyme = g.input('gex_index_mix','v3 sample-index PCR master mix',K.CATALYST,source=guide)
    indexed = g.product('gex_indexed','Amplified indexed GEX library',K.MOLECULAR,
                        state=gex_reference(insert),inferred=True)
    g.react('gex_index','INFERRED — amplify and index the cleaned GEX precursor',S.PCR,
            ((cleaned,R.TEMPLATE),(si,R.STRUCTURAL),(i7,R.STRUCTURAL),(enzyme,R.CATALYST)),(indexed,),
            geometry=PCRGeometry.unavailable(cleaned.state,
                reason='The guide supplies SI and i7 primer classes. Their exact study contacts remain open.'),
            source=guide)
    a = cleanup(g,'gex_index_clean','v3 double-sided SPRIselect after indexing; elute 30 µl in EB',indexed)
    g.declare_reviewed_scope((
        'gex_fragmentation_mix', 'gex_library', 'gex_preligation_clean_condition',
        'gex_preligation_clean', 'gex_adaptor', 'gex_ligase', 'gex_adapter_ligation',
        'gex_ligation_clean_condition', 'gex_ligation_clean', 'gex_si', 'gex_i7',
        'gex_index_mix', 'gex_index', 'gex_index_clean_condition', 'gex_index_clean',
    ), guide + '; selected GEX handoff in the published Methods; guide geometry is conditional.')
    tags=cleanup(g,'tag_cleanup','Source1.4xSPRI5minRT/5minmagnet/2x80percentethanol/elute24ulwater',tags)
    tag_state=unknown_scene('Recovered feature-derived DNA preparation; exact strand inventory unresolved')
    h=g.product('hto_six_ul','Source6ulof24ultagstockforHTOindexPCR',K.MOLECULAR,state=tag_state);d=g.product('adt_six_ul','Source6ulof24ultagstockforADTindexPCR',K.MOLECULAR,state=tag_state);r=g.product('tag_twelve_ul','Source12ultagstockremainder',K.MOLECULAR)
    g.react('tag_aliquots','Actual6ulHTO+6ulADT aliquots fromsame24ulstock',S.SPLIT,((tags,R.TEMPLATE),),(h,d,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Actualunusedtagstock.'))
    libs=[('gex',a)]
    for name,part in [('hto',h),('adt',d)]:
        pcr_source = 'Published inCITE-seq Methods, HTO/ADT library construction'
        index_stock = g.input(name+'_index_mix', name.upper()+' index primer mix',
                              K.MOLECULAR, source=pcr_source)
        forward = g.product(name+'_forward', 'Forward primer contribution', K.OLIGO)
        reverse = g.product(name+'_reverse', 'Reverse primer contribution', K.OLIGO)
        g.react(name+'_index_mix_inventory', 'Identify the primer roles in this index mix',
                S.GENERIC, ((index_stock,R.TEMPLATE),), (forward,reverse),
                source=pcr_source, changes_molecule=False)
        master_mix = g.input(name+'_master_mix', 'NEBNext 2× Master Mix (M0541L) for this PCR',
                             K.MOLECULAR, source=pcr_source)
        catalyst = g.product(name+'_polymerase', 'Polymerase in the NEBNext master mix', K.CATALYST)
        other_components = g.product(name+'_master_mix_components',
                                     'Other components of the same NEBNext master mix', K.MOLECULAR)
        g.react(name+'_master_mix_inventory', 'Identify co-present master mix contributions',
                S.GENERIC, ((master_mix,R.TEMPLATE),), (catalyst,other_components),
                source=pcr_source, changes_molecule=False)
        amplified=g.product(name+'_index_pcr_product','Amplified '+name.upper()+' library and reaction companions',
                            K.MOLECULAR)
        g.react(name+'_index_pcr','Index the separate '+name.upper()+' aliquot in the reported 21-cycle PCR',
                S.PCR,((part,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                       (catalyst,R.CATALYST),(other_components,R.STRUCTURAL)),(amplified,),
                geometry=PCRGeometry.unavailable(part.state,reason='The study names the modality-specific index mix. Exact oligos and precursor footprints remain unresolved.'))
        part=cleanup(g,name+'_cleanup','Source2xSPRI10min/5minmagnet/2xethanol/elute20ulEB',amplified);libs.append((name,part))
    chosen=[]
    for name,part in libs:
        part=qc(g,name+'_qc','SourceQubit/TapeStationanalyticalaliquots,amountunassigned',part);chosen.append(aliquot(g,name+'_pool_input','Selected'+name+'libraryaliquotforactualNGSpool;volumeunassigned',part))
    pool=g.product('library_pool','ActualGEX+HTO+ADTselectedlibrarypool',K.MOLECULAR);g.react('pool_libraries','Sourcephysicalpoolthreeactuallibraryclasses; noassumedequimolarratio',S.POOL,tuple((x,R.TEMPLATE)for x in chosen),(pool,))
    library = g.product('library', 'Pooled gene-expression, HTO and ADT libraries', K.LIBRARY)
    run_source = 'Published InCITE-seq Methods, gene expression and tag library sequencing'
    platform = g.input('nextseq_500', 'Illumina NextSeq 500 with the reported 75-cycle kit',
                       K.CONDITION, source=run_source)
    g.react('loading', 'Load the pooled libraries on the NextSeq 500', S.GENERIC,
            ((pool, R.TEMPLATE), (platform, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, 'loading', library.id), run_source)
    read_lengths = {'Read 1': 28, 'Index 1 (i7)': 8, 'Read 2': 55}
    g.sequence(library, SequencingPlan(
        acquired_roles=tuple(read_lengths), read_lengths=read_lengths,
        deposited_reads=(DepositedReadLayout(
            'SRR13272359', (('Archived block', 55),), 'https://www.ncbi.nlm.nih.gov/sra/SRR13272359',
        ),),
        limitation='Published Methods report a NextSeq 500 75-cycle kit. The nearby v3.1 '
                   'experiment is a separate snRNA-seq comparison. After sequencing, '
                   'DemuxEM assigns hashtag observations to nuclei and filters ambiguous '
                   'treatment assignments. The physical tag and RNA libraries were pooled '
                   'before the run. Exact tag, bead, primer and index contacts remain open.'))
    g.declare_reviewed_scope((
        'hela_cells', 'nucleus_extract', 'extraction_preparation', 'fix_permeabilize', 'fa_nt',
        'quench', 'glycine', 'fix_pellet', 'fix_pellet_condition', 'block', 'block_stock',
        'block_pellet', 'block_pellet_condition', 'stain', 'p65_antibody_tag', 'nucleus_hash',
        'stain_buffer_stock', 'stain_wash', 'stain_wash_condition', 'resuspend', 'resuspend_buffer',
    ), 'Published Methods, Nuclei extraction and Intranuclear antibody staining of nuclear suspensions.')
    g.declare_reviewed_scope((
        'nucleus_load', 'other_hashed_nuclei', 'gem', 'gem_preparation', 'cdna_amp', 'amp_preparation',
        'size_split', 'size_conditions', 'wta_wash', 'wta_wash_condition', 'wta_aliquot',
        'tag_cleanup', 'tag_cleanup_condition', 'tag_aliquots',
    ), 'Published Methods, inCITE-seq, from HeLa channel loading to recovered WTA and tag fractions. '
       'Stock identities and local operations are reported. Exact kit revision, molecules and junctions remain open.')
    g.declare_reviewed_scope(tuple(
        name + '_' + item for name in ('hto', 'adt') for item in (
            'index_mix', 'index_mix_inventory', 'master_mix', 'master_mix_inventory', 'index_pcr',
            'cleanup', 'cleanup_condition',
        )
    ), 'Published Methods, inCITE-seq, independent HTO and ADT library construction and SPRI cleanup.')
    g.declare_reviewed_scope((
        'gex_qc', 'hto_qc', 'adt_qc', 'gex_pool_input', 'hto_pool_input', 'adt_pool_input', 'pool_libraries',
    ), 'Published Methods, inCITE-seq, Qubit and TapeStation checks followed by library pooling.')
    g.add_source_item(SourceItem(
        'unassembled', 'Native Chromium and antibody-derived library molecular geometry',
        'Published Methods establish preparation order and independently pooled library classes. '
        'The actual study kit revision, tag orders, occupied ligation and PCR contacts, and feature read placements remain open.'))
    return g

PAGE_FILE = 'incite-seq.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations
    from protocol_graph import AnnotationSlot
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['wta_ten_ul']
    workflow = Workflow(MolecularState('Selected whole-transcriptome cDNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, action, note in (
        ('gex_tailed', 'Fragment, repair and dA-tail the WTA cDNA',
         'The representative duplex shows the two 3′ dA overhangs from the guide route.'),
        ('gex_ligated', 'Attach the GEX adapters',
         'The end regions remain attached to the same transcript-derived interval. Exact junction bases remain open.'),
        ('gex_index_clean_kept', 'Amplify and index the retained GEX fragments',
         'The manufacturer reference traces the nucleus barcode, UMI and sample-index positions. '
         'The study-selected member remains open.'),
    ):
        output = graph.materials[key]
        workflow.react(action, output.state.rows(), name=output.label, note=note)
    return '\n'.join((
        head('inCITE-seq'), '<main class="wrap"><h1>inCITE-seq</h1>',
        '<p><a href="01_incite-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>For the pooled HeLa experiment, transcript-derived reads profile nuclear RNA. '
        'Antibody-derived tags report p65 and nucleus hashtags support treatment demultiplexing. '
        'All three libraries were pooled after their separate preparation.</p>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'],
                      'GEX reference: 16-base nucleus barcode and 12-base UMI', 'extract'),
            read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'],
                      'Sample index. The selected index assignments remain open.', 'demultiplex'),
            read_spec('Read 2', plan.read_lengths['Read 2'],
                      'Transcript-derived sequence for GEX. Exact tag read positions remain open.', 'include'),
        ), 'The published NextSeq schedule is 28/8/55. The matched HeLa archive preserves one '
           'fixed 55-base block.'),
        panel(graph.materials['gex_index_clean_kept'].state.rows(),
              caption='INFERRED — gene-expression library reference with nucleus barcode, UMI and sample index'),
        '<h2>From the selected cDNA fraction to the gene-expression library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full gene-expression production route</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'gex_pool_input_chosen')), '</details>',
        '<details><summary>Separate hashtag and antibody-tag library preparations</summary>',
        *(workflow_panel(workflow_from_protocol_graph(graph, terminal))
          for terminal in ('hto_pool_input_chosen', 'adt_pool_input_chosen')),
        '</details>',
        '<details><summary>Pooled loading, archive evidence and conditional contacts</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'pool_libraries'})),
        deposited_read_layouts(plan), info(plan.limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('ActualGEX10of40input',g.steps['gex_library'].inputs[0].material,'wta_ten_ul');c('WTA30ulremainder','wta_thirty_ul'in g.terminals,True);c('Tag12ulremainder','tag_twelve_ul'in g.terminals,True);c('Two6ultagaliquots',len(g.steps['tag_aliquots'].outputs),3);c('HTOusesitsownaliquot',g.steps['hto_index_pcr'].inputs[0].material,'hto_six_ul');c('ADTusesitsownaliquot',g.steps['adt_index_pcr'].inputs[0].material,'adt_six_ul');c('Sourcebothnuclearpopulationscontribute',len(g.steps['pool_nuclei'].inputs),2);c('Threeactuallibraryclassespooled',len(g.steps['pool_libraries'].inputs),3);c('Sequencingstockremaindersretained',all(n+'_pool_input_remainder'in g.terminals for n in ('gex','hto','adt')),True);c('NoFACSselectionborrowed',all(s.kind!=S.SELECTION for s in g.steps.values()),True);c('KnownBSAinstocknotjustcondition',g.materials['block_stock'].kind,K.MOLECULAR);c('Privatepartialgraph',bool(g.publication_problems()),True)
    c('Resuspension is a handling step on the stained nuclei', g.steps['resuspend'].changes_molecule, False)
    original = g.materials['wta_ten_ul'].state.strands['top'].segs[0]
    c('GEX comparator preserves the same transcript interval through ligation and indexing',
      all(original in g.materials[key].state.strands['top'].segs
          for key in ('gex_tailed', 'gex_ligated', 'gex_indexed', 'gex_pool_input_chosen')), True)
    c('The archive block is distinct from the paper cycle schedule',
      g.sequencing['library'].deposited_reads[0].reads, (('Archived block', 55),))
    c.report()
if __name__=='__main__':selftest()
