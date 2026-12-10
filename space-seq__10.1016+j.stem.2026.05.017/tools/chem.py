"""SPACE-seq associated-author-manuscript selected Tigre route; private partial model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature
from illumina import TRUSEQ_READ1
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
TITLE='SPACE-seq: associated-manuscript selected Tigre spatial library'
AUTHORITY='PMC13401910.1/NIHMS2190436 associated-author-manuscript Methods246–254/analysis264, DOI10.1016/j.stem.2026.05.017. Publisher Supplemental Table 2 supplies named PCR oligos. Final article body and full version equivalence remain unverified.'
PRINTED_BEAD='TTT_PC_GCCGGTAATACGACTCACTATAGGGCTACACGACGCTCTTCCGATCTJJJJJJJJTCTTCAGCGTTCCCGAGAJJJJJJNNNNNNNNVT30'
PREFIX='GCCGGTAATACGACTCACTATAGGG'+TRUSEQ_READ1[11:]
SPACER='TCTTCAGCGTTCCCGAGA'
NOTICE='WITHIN ASSOCIATED AUTHOR MANUSCRIPT: Methods246 printed bead has8N but prose says7nt UMI; Methods246 prints8+6J, while analysis264 prints8+7J. Local inventory preserves Methods246 literal8N/8+6J. Final-body/SI identity not verified; this is not a claim of a final-publication error.'
HOST_SOURCE = 'SPACE-seq associated manuscript PMC13401910 lines 246–252, whole-transcriptome branch'
SLIDE_SEQ_SOURCE = 'Stickels et al., published Slide-seqV2 Methods, PCR cleanup and Nextera Tagmentation, PMC8606189'

PRIMER_TABLE = '1-s2.0-S1934590926002274-mmc3.xlsx.txt'
PCR_ORDERS = {
    'P5-CARLIN-F1': 'ACACTCTTTCCCTACACGACGCTCTTCCGAT',
    'TA-RA-Spatial-PCR1-F': 'GACGAGTCGGATCTCCCTTT',
    'P5-PR1': 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC',
    'Tigre_Bulk_PCR2_R': 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTGCTCGGTACCTCGCGAAT',
    'P5': 'AATGATACGGCGACCACCGA',
    'Spatial_Lib_Prep_i7_index': 'CAAGCAGAAGACGGCATACGAGATNNNNNNNNGTGACTGGAGTTCAGACGTGT',
}
INDEX_PARTS = (
    Segment('P7 arm', PCR_ORDERS['Spatial_Lib_Prep_i7_index'][:-28], 'p7'),
    Segment('i7 sample index', 'N'*8, 'i7', placeholder=True,
            feature=feature('space_i7', 'sample_index', 'unknown')),
    Segment('Read 2 landing', PCR_ORDERS['Spatial_Lib_Prep_i7_index'][-20:], 'r2'),
)


def indexing_states():
    precursor = Construct([
        Segment('P5-PR1 arm', PCR_ORDERS['P5-PR1'], 'r1'),
        Segment('internal spatial DARLIN sequence', '[interior unassembled]', placeholder=True),
        *complement_segments([Segment('Tigre PCR2 reverse arm', PCR_ORDERS['Tigre_Bulk_PCR2_R'], 'r2')]),
    ], 'Representative cleaned Tigre PCR2 duplex')
    geometry = PCRGeometry.exact(
        precursor, PCRPrimer('P5', PCR_ORDERS['P5'], len(PCR_ORDERS['P5'])),
        PCRPrimer('Spatial_Lib_Prep_i7_index', PCR_ORDERS['Spatial_Lib_Prep_i7_index'], len(INDEX_PARTS[-1].top)),
        statement='Publisher primer table supports two exact terminal sites on the cleaned Tigre PCR2 duplex.',
    )
    product = Construct([*precursor.segments, *complement_segments(INDEX_PARTS[:-1])],
                        'Indexed Tigre duplex with unassembled interior')
    return precursor, geometry, product


def inventory():
    sc=Scene();sc.strand('bead',[Segment('source_start','TTT'),Segment('photocleavable_linker','[PC]',placeholder=True),Segment('source_handle',PREFIX),Segment('spatial_barcode_first','J'*8,placeholder=True,feature=feature('space_bead','spatial_barcode','unknown')),Segment('source_split_barcode_spacer',SPACER),Segment('spatial_barcode_second','J'*6,placeholder=True,feature=feature('space_bead','spatial_barcode','unknown')),Segment('printed_UMI','N'*8,placeholder=True,feature=feature('space_umi','umi','random'),note='Literal8N; prose7nt conflictingwithinassociatedMS'),Segment('pre_polyT_anchor','V',placeholder=True,note='PrintedVprecedesT30;notaddedtoUMI'),Segment('polyT','T'*30)],mod5='bead attachment; detailed linker chemistry unassembled')
    return sc

def unknown():
    sc=Scene();sc.strand('unknown',[Segment('unknown','[unassembled]',placeholder=True)]);return sc

def capture_end_inventory():
    sc=Scene();sc.strand('capture_oligo',[Segment('capture_sequence','[CS1/CS2/CS2L unassembled]',placeholder=True)],mod5='P')
    return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('section','Source10umcryosectionfromengineeredDARLINtissue; genotyping/editingupstreamnotassembled',K.BIOLOGICAL,primary=True)
    def terminal(m,why,disp=Disposition.STORED):g.mark_terminal(Terminal(m.id,disp,why))
    def clean(key,label):
        nonlocal x
        b=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Sourcephysicallyretainedmaterial;recovery/carryoverunassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actualsourcewash/cleanupunretainedfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w));g.discard(w,'Physicalfractionnotperfectmolecularselection');x=y
    def mix(key,label,primers=(),enz=True):
        stock=g.input(key+'_bulk',label,K.MOLECULAR);b=g.product(key+'_buffer','Buffercomponentofsamebulkaddition',K.CONDITION);parts=[b];ps=[];cat=None
        for i,p in enumerate(primers):
            state = None
            if p in PCR_ORDERS:
                state = Scene()
                segments = INDEX_PARTS if p == 'Spatial_Lib_Prep_i7_index' else [Segment(p, PCR_ORDERS[p])]
                state.strand(p, segments)
            m=g.product(key+'_primer_'+str(i),p+'; same bulk component',K.OLIGO,state=state)
            parts.append(m);ps.append(m)
        if enz:cat=g.product(key+'_enzyme','Enzymecomponentofsamebulkaddition;sourceidentityinbulklabel',K.CATALYST);parts.append(cat)
        g.react(key+'_components','Representonebulkadditioncomponents;notphysicalseparation',S.GENERIC,((stock,R.TEMPLATE),),parts,changes_molecule=False)
        return b,ps,cat
    def pcr(key,label,primernames,*,state=None,geometry=None):
        nonlocal x
        b,ps,e=mix(key,'SourceKAPAHiFiHotStartReadyMix079589350001/actualPCRprimerpair',primernames)
        if geometry is None:
            geometry = PCRGeometry.unavailable(
                x.state or unknown(),
                reason='Publisher primer orders reviewed. Substrate landing and internal strands remain unassembled.',
            )
        y=g.product(key+'_product','Source amplicon with explicitly scoped assembled ends',K.MOLECULAR,state=state)
        g.react(key,label,S.PCR,((x,R.TEMPLATE),(b,R.CONDITION),(e,R.CATALYST),*((p,R.STRUCTURAL)for p in ps)),(y,),geometry=geometry)
        x=y
    puck=g.input('puck','SourcepredecodedSlide-seqbarcodedbeadpuck;fullpuckassembly/versionunassembled',K.MOLECULAR,state=inventory(),chemical_state={'literal_ordering':PRINTED_BEAD,'PC_after_first_bases':3,'scope':NOTICE})
    capture_source = 'Associated Cell Stem Cell author manuscript, STAR Methods line 248 and Key Resources Table'
    cs = g.input('capture_oligos', 'Source 5′-phosphorylated CS1/CS2/CS2L mixture',
                 K.OLIGO, state=capture_end_inventory(), chemical_state={'five_prime':'P'},
                 source=capture_source)
    splint_view = Scene()
    splint_view.strand('splint', [
        Segment('splint_sequence', '[Splint Oligo]', placeholder=True)
    ], label='Separately supplied splint; no occupied pairing assigned')
    spl = g.input('splint', 'Source Splint Oligo', K.OLIGO, state=splint_view, source=capture_source)
    lig = g.input('capture_ligase', 'Source T4 DNA ligase M0202, 37 °C for 1 hour', K.CATALYST, source=capture_source)
    targetpuck = g.product('targeted_puck',
                           'Modified puck with retained poly(dT) and target-specific capture molecules',
                           K.MOLECULAR)
    g.react('modify_puck', 'Splint-ligate target-specific capture oligos to the puck',
            S.LIGATION, ((puck,R.TEMPLATE),(cs,R.STRUCTURAL),(spl,R.STRUCTURAL),(lig,R.CATALYST)),
            (targetpuck,), geometry=AdapterLigationGeometry.unavailable(
                'The associated Methods specify phosphorylated capture oligos and a separately '
                'supplied splint. The occupied pairing on the bead and sealed junction remain open.',
                puck.state, cs.state, spl.state), source=capture_source)
    b=g.input('hyb_buffer','Source6xSSC/RNaseinh2Uul/minimum15minRT',K.CONDITION);cap=g.product('captured','Sourcepuck-associatedRNA/tissuepreparation;RNAsequences/occupancyunassembled',K.MOLECULAR);g.react('capture_rna','SourceRNAhybridizationoncapturepuck',S.HYBRIDIZATION,((x,R.TEMPLATE),(targetpuck,R.STRUCTURAL),(b,R.CONDITION)),(cap,));x=cap
    clean('rt_dip','Sourcepuckdippedin1xMaximaRTbuffer')
    template=g.product('rna_component','SamepuckRNAtemplatecomponent;notphysicalfraction',K.MOLECULAR);primer=g.product('retained_bead_primers','Co-retainedbeadpolyT/customcaptureprimercomponent;notnewstockaddition',K.OLIGO);g.react('bead_components','Representretainedpucktemplate/primercomponents',S.GENERIC,((x,R.TEMPLATE),),(template,primer),changes_molecule=False);x=template
    b,ps,e=mix('rt','SourceMaximaHMinus10Uul/RTbuffer/dNTP1mM/NxGenRNaseinh1Uul/TSO2.5uM',('TemplateSwitchOligo',))
    first = g.product('rt_first_strands', 'Puck-bound first-strand synthesis intermediates',
                      K.MOLECULAR)
    g.react('rt', 'Extend the bead-bound RNA capture primers', S.REVERSE_TRANSCRIPTION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (e, R.CATALYST), (b, R.CONDITION)),
            (first,))
    y = g.product('rt_product', 'Puck-bound cDNA with possible switched and unswitched products; '
                  'whole junctions unassigned', K.MOLECULAR)
    g.react('rt_switch', 'Template switch within the same puck-bound RT incubation',
            S.TEMPLATE_SWITCHING,
            ((first, R.TEMPLATE), (ps[0], R.STRUCTURAL), (e, R.CATALYST), (b, R.CONDITION)),
            (y,), source='Published SPACE-seq Methods: one incubation at room temperature for '
                         '30 min then 52 °C for 90 min; no separate switch incubation.')
    x = y
    pk=g.input('clearing_mix','Sourceequalvolume100mMTris/200mMNaCl/2percentSDS/5mMEDTA/16UmlPK;stocknotfinaldoubledconcentrations',K.CATALYST);y=g.product('cleared','Sourceproteolyzedtissue/puckRTmixture',K.MOLECULAR);g.react('clear_tissue','Source37C30minPKclearing',S.DEPROTEINIZATION,((x,R.TEMPLATE),(pk,R.CATALYST)),(y,));x=y
    b=g.input('bead_release_condition','Sourcevigorouspipetting/washes/centrifugation',K.CONDITION);beads=g.product('recovered_beads','Sourceindividualbeadsrecoveredfrompuck;boundcDNAsretained',K.MOLECULAR);res=g.product('residual_puck','Residualpuck/tissuematerial;composition/laterfateunassigned',K.BIOLOGICAL);wash=g.product('release_washes','Actualbead-recoverywash/supernatantfractions',K.WASTE);g.react('recover_beads','Sourcephysicalbeadreleaseandcollection',S.EXTRACTION,((x,R.TEMPLATE),(b,R.CONDITION)),(beads,res,wash));terminal(res,'Residualmaterialnotdeclaredempty',Disposition.UNRESOLVED);g.discard(wash,'Actualcollectionwashes');x=beads
    b,ps,e=mix('second','SourceKlenow125Uml/dNTP1mM/MaximaRTbuffer/dN-SMRT10uM',('dN-SMRT',));y=g.product('second_product','Sourcebead-associatedsecondstrand/cDNAmixture;wholeproductsunassembled',K.MOLECULAR);g.react('second','SourceKlenowsecond-strandsynthesis;time/temperaturedelegated23notassigned',S.EXTENSION,((x,R.TEMPLATE),(ps[0],R.STRUCTURAL),(e,R.CATALYST),(b,R.CONDITION)),(y,));x=y;clean('recover_second','Sourcecentrifugationrecoversbeads')
    b,ps,e=mix('amp','SourceTerraDirectPCRbuffer/Terra25Uml/forward2uM/reverse2uM;selectedSMART-PCR-Ronly',('TruSeqPCRhandleforward','SMART-PCR-R'))
    master=g.product('amp_master','Sourcebeadswithcompleteamplificationmixturebefore50uldivision',K.MOLECULAR);g.react('amp_mix','SourcecDNAamplificationmixtureaddition',S.GENERIC,((x,R.TEMPLATE),(e,R.CATALYST),(ps[0],R.STRUCTURAL),(ps[1],R.STRUCTURAL),(b,R.CONDITION)),(master,),changes_molecule=False)
    selected=g.product('amp_selected50','Sourceone50ulproductionreaction;totalmastervolumenotassigned',K.MOLECULAR);others=g.product('amp_parallel','Other50ulparallelproductionreactions;numberandpoolingnotexpanded',K.MOLECULAR);g.react('amp_allocate','Source50ulreactiondivision',S.SPLIT,((master,R.TEMPLATE),),(selected,others));terminal(others,'Otheractualparallelproductionreactionsnotreconstructed',Disposition.UNRESOLVED);x=selected
    y=g.product('amp_product','SourceamplifiedcDNA;wholeamplicon/retainedreagentsunassembled',K.MOLECULAR);g.react('amplify','SourceTerraamplification;cycleprogrammeunassignedinthisselectedscope',S.MAGIC,((x,R.TEMPLATE),),(y,),reason='Source50ulaliquotalreadycontainsactualenzymeandbothprimers;program/wholeproductunassembled,noextraenzymeaddition.');x=y;clean('amp_clean','Source1.2xSPRIselect')
    target = g.product('target10ng', 'Source 10 ng cDNA allocated to the selected Tigre route',
                       K.MOLECULAR)
    # Preserve the selected endogenous transcript branch without assigning the separate targeted library.
    host_bead = tuple(puck.state.strands['bead'].segs[2:])
    host_cdna = Segment('Host transcript-derived cDNA interval', 'X' * 24, placeholder=True)
    transcriptome = Scene.duplex([*host_bead, host_cdna], on=host_cdna.name,
                                 label='INFERRED — amplified host cDNA retaining its bead-derived intervals')
    transcriptome.note('top', 'The printed bead oligo supplies this projected interval. '
                       'Exact junctions, bead identity and sequence-read offsets remain open.')
    rna = g.product('transcriptome_allocation', 'Whole-transcriptome Slide-seqV2 cDNA allocation',
                    K.MOLECULAR, state=transcriptome)
    rem = g.product('other_cdna', 'Other cDNA allocations and stock with unassigned fates',
                    K.MOLECULAR)
    g.react('split_libraries', 'Allocate cleaned cDNA to separate library routes', S.SPLIT,
            ((x, R.TEMPLATE),), (target, rna, rem))
    terminal(rem, 'Other allocations and stock fates remain open.', Disposition.UNRESOLVED)
    prepare_host_library(g, rna, host_bead, host_cdna)
    x = target
    pcr('darlin1','Source10cyclefirstspatialDARLINPCR',('P5-CARLIN-F1','TA-RA-Spatial-PCR1-F'));clean('darlin1_clean','Source1.2xSPRIselect')
    precursor, index_geometry, indexed = indexing_states()
    pcr('darlin2','SourceTigresecondDARLINPCR;cyclecountunassigned',('P5-PR1','Tigre_Bulk_PCR2_R'),state=precursor);clean('darlin2_clean','Source1.2xSPRIselect')
    half=g.product('final_half','SourcehalfpurifiedsecondPCRproduct',K.MOLECULAR,state=x.state);other=g.product('other_half','Sourceotherhalfpurifiedproduct',K.MOLECULAR,state=x.state);g.react('half_for_index','Sourcehalfproductallocation',S.SPLIT,((x,R.TEMPLATE),),(half,other));terminal(other,'Untransferredhalf;lateruseunassigned');x=half
    pcr('index','Source10cyclefinalindexPCR',('P5','Spatial_Lib_Prep_i7_index'),state=indexed,geometry=index_geometry);clean('size_select','Source.5x/1.2xdouble-sidedSPRIselect;retainedfraction/sideclassesnotsequence-assigned')
    qc=g.product('qc','SourceQubit/BioAnalyzeranalyticalallocations;volumesunassigned',K.QC);prod=g.product('production','Sourceproductionlibraryafteranalyticalallocations',K.MOLECULAR);g.react('qc_split','Actualsourceanalyticalallocations',S.SPLIT,((x,R.TEMPLATE),),(prod,qc));terminal(qc,'Actualanalyticalmaterialnotreturned',Disposition.QC);x=prod
    phix=g.input('phix','SourcePhiXControlv3DNAsequencing-libraryspike10percent;normalizationvolumeunassigned',K.MOLECULAR);lib=g.product('library','SourceDARLINlibraryplusPhiX;wholeDNA/readlandinggeometryunassembled',K.LIBRARY);g.react('sequence_mix','SourcephysicalPhiXspike',S.GENERIC,((x,R.TEMPLATE),(phix,R.SPIKE_IN)),(lib,),changes_molecule=False)
    read_lengths = {'Read 1': 50, 'Index 1 (i7)': 8, 'Read 2': 350}
    sequencing_source = 'Associated PMC13401910 Methods, spatial DARLIN-array libraries, line 254'
    instrument = g.input('darlin_platform', 'Illumina MiSeq v2 (500-cycle kit) or NextSeq 1000/2000 P1 (600-cycle kit)',
                         K.CONDITION, source=sequencing_source)
    submitted = g.product('submitted_library', 'DARLIN library and PhiX at sequencing submission',
                          K.LIBRARY, state=lib.state)
    g.react('submit_library', 'Submit the prepared DARLIN library for sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((phix.id, 'sequence_mix', instrument.id, 'submit_library', submitted.id),
                             sequencing_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=tuple(read_lengths),
        read_lengths=read_lengths,
        limitation='Associated manuscript Methods, spatial DARLIN branch. Exact read footprints '
                   'and sample-index values are unassigned. ' + NOTICE,
    ))
    g.add_source_item(SourceItem('selected',AUTHORITY,NOTICE));return g

PAGE_FILE = 'space-seq.html'


def prepare_host_library(graph, allocation, bead, insert):
    source = HOST_SOURCE + '; ' + SLIDE_SEQ_SOURCE
    tag_mix = graph.input('host_tag_mix', 'Slide-seqV2 Nextera XT tagmentation stock', K.MOLECULAR,
                          source=source, inferred=True)
    transposase = graph.product('host_xt_enzyme', 'Transposase contribution of the loaded stock',
                               K.CATALYST, inferred=True)
    adapters = graph.product('host_xt_adapters', 'Adapter contribution of the same loaded stock',
                              K.ADAPTER, inferred=True)
    graph.react('host_xt_components', 'Identify the coupled contributions of one XT stock',
                S.GENERIC, ((tag_mix, R.TEMPLATE),), (transposase, adapters),
                source=source, changes_molecule=False)
    tag_arm = role('Nextera XT derived end; native junction open')
    view = Scene.duplex([*bead, insert, tag_arm], on=insert.name, unpaired=(tag_arm.name + "'",),
                        label='INFERRED — selected tagmented host fragment retaining bead identifiers')
    tagged = graph.product('host_tagged_fragment', 'Tagmented host cDNA candidate', K.MOLECULAR,
                           state=view, inferred=True)
    graph.react('host_tagment', 'INFERRED — tagment the recovered whole-transcriptome cDNA',
                S.TAGMENTATION, ((allocation, R.TEMPLATE), (transposase, R.CATALYST),
                                  (adapters, R.STRUCTURAL)), (tagged,), source=source)
    fwd = graph.input('host_truseq5', 'Slide-seqV2 TruSeq5 primer role', K.OLIGO,
                      source=source, inferred=True)
    rev = graph.input('host_n700', 'Slide-seqV2 indexed N700 primer role', K.OLIGO,
                      source=source, inferred=True)
    mix = graph.input('host_pcr_mix', 'Slide-seqV2 library enrichment mix', K.CATALYST,
                      source=source, inferred=True)
    i7 = Segment('i7 sample-index interval', 'N' * 8, placeholder=True,
                 feature=feature('space_host.i7', 'sample_index', 'unknown'))
    left = role('Unassigned amplified left end')
    right = role('Unassigned amplified right end')
    amplified_view = Scene.duplex([left, *bead, insert, tag_arm, i7, right], on=insert.name,
                                  unpaired=(left.name + "'", tag_arm.name + "'", right.name + "'"),
                                  label='INFERRED — host library strand class with the reported index span')
    amplified_view.note('top', 'Preserve barcode, UMI and transcript-derived intervals. '
                        'Exact occupied junctions and index member remain open.')
    amplified = graph.product('host_enriched', 'Amplified host transcriptome library candidate',
                               K.MOLECULAR, state=amplified_view, inferred=True)
    graph.react('host_enrich', 'INFERRED — enrich and index the transcriptome library',
                S.PCR, ((tagged, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (mix, R.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    tagged.state, reason='The cited Slide-seqV2 method identifies the primer families. '
                                         'The host-study ordered primers and occupied contacts remain open.'),
                source=source)
    beads = graph.input('host_index_clean_beads', 'Slide-seqV2 recovery bead stock', K.SELECTION,
                        source=source, inferred=True)
    library = graph.product('host_sequence_library', 'Recovered whole-transcriptome library',
                            K.LIBRARY, state=amplified.state, inferred=True)
    discarded = graph.product('host_recovery_excluded', 'Material outside the retained host library', K.WASTE)
    graph.react('host_recover_library', 'INFERRED — recover the indexed host library',
                S.CLEANUP, ((amplified, R.TEMPLATE), (beads, R.SELECTION)), (library, discarded), source=source)
    graph.discard(discarded, 'Excluded by guide-reference cleanup. Exact partition remains open.')
    graph.declare_reviewed_scope(('host_tagment', tag_mix.id, 'host_xt_components', 'host_enrich', fwd.id, rev.id, mix.id,
                                  beads.id, 'host_recover_library', library.id), source)
    graph.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
        read_lengths={'Read 1': 50, 'Index 1 (i7)': 8, 'Read 2': 50},
        read_uses={'Read 1': 'Extract the spatial bead barcode and molecular identifier.',
                   'Index 1 (i7)': 'Identify the sample.',
                   'Read 2': 'Map the host transcript-derived sequence.'},
        limitation='The SPACE-seq associated manuscript specifies the transcriptome run. '
                   'Slide-seqV2 supplies the read roles. Native UMI boundaries, exact primer '
                   'contacts and the source-specific index member remain open.'))


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'SPACE-seq native transcriptome handoff'
    plan = graph.sequencing['host_sequence_library']
    start = graph.materials['transcriptome_allocation']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('host_tagged_fragment', 'INFERRED — tagment the recovered host cDNA',
         'The selected fragment retains the bead-derived identifiers. The occupied XT insertion site remains open.'),
        ('host_enriched', 'INFERRED — amplify and index the transcriptome library',
         'The delegated Slide-seqV2 preparation supplies the two primer families. The selected i7 member remains open.'),
        ('host_sequence_library', 'INFERRED — recover the indexed host library',
         'The two mate reads supply bead identifiers and transcript sequence.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec(read, plan.read_lengths[read], plan.read_uses[read], handling)
                         for read, handling in zip(plan.acquired_roles, ('extract', 'extract', 'include'), strict=True)),
                        plan.limitation),
        info('The associated manuscript reports 50-base mates and an 8-base i7 read for the '
             'host transcriptome on NextSeq 1000/2000. The printed bead order contains eight N '
             'positions while the prose gives seven UMI bases. This view preserves the printed '
             'bead intervals and leaves the native UMI extraction boundary open.'),
        '<h2>From the recovered host cDNA to the transcriptome library</h2>',
        workflow_panel(retained),
        '<details><summary>Full host cDNA handoff and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'host_sequence_library', stop_steps={'amp_clean'})),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph();sc=inventory()
    c('Wholeliteralprintedbead','TTT_PC_'+PREFIX+'J'*8+SPACER+'J'*6+'N'*8+'VT30',PRINTED_BEAD)
    c('PrintedUMIkeeps8notprose7',len(sc.strands['bead'].segs[6].top),8)
    c('Printedsecondspatialblockkeeps6notanalysis7',len(sc.strands['bead'].segs[5].top),6)
    c('Samefeatureidentityacrosssplitspatialcode',sc.strands['bead'].segs[3].feature,sc.strands['bead'].segs[5].feature)
    c('CustomcapturebeforeRNAhybridization',g.steps['capture_rna'].inputs[1].material,'targeted_puck')
    c('RTretainedprimercomponentnotnewbeadstock',[(i.material,i.role)for i in g.steps['rt'].inputs if i.role==R.STRUCTURAL][0],('retained_bead_primers',R.STRUCTURAL))
    c('Proteinaseclearingtypedproteolysis',g.steps['clear_tissue'].kind,S.DEPROTEINIZATION)
    c('ParallelPCRfatesexplicit',g.terminals['amp_parallel'].disposition,Disposition.UNRESOLVED)
    c('Host tagmentation uses the retained transcriptome allocation',
      g.steps['host_tagment'].inputs[0].material, 'transcriptome_allocation')
    c('Readout preserves the transcriptome run and independent i7 read',
      g.sequencing['host_sequence_library'].read_lengths,
      {'Read 1': 50, 'Index 1 (i7)': 8, 'Read 2': 50})
    c('Finalhalfstockpreserved',g.terminals['other_half'].disposition,Disposition.STORED)
    c('PhiXphysicalDNArole',[(i.material,i.role)for i in g.steps['sequence_mix'].inputs if i.role==R.SPIKE_IN],[('phix',R.SPIKE_IN)])
    c('Knowncapture5Pdrawn',capture_end_inventory().strands['capture_oligo'].mod5,'P')
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'space-seq__10.1016+j.stem.2026.05.017'/'j.stem.2026.05.017_PMC13401910.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC13401910.1/PMC13401910.1.xml via tools/get_sources.py; Methods246')
    if have(c,source):c('Wholeprintedbeadagainstselectedoriginal',PRINTED_BEAD in source.path.read_text(),True)
    table=Source(source.path.with_name(PRIMER_TABLE), 'Elsevier published primer workbook')
    if have(c,table):
        rows={fields[0]:fields[2] for line in table.path.read_text().splitlines()
              if len(fields := line.split('\t')) >= 3}
        for name, order in PCR_ORDERS.items():
            c(f'Publisher workbook order for {name}', rows.get(name), order)
    c('Both indexing sites computed on retained duplex',g.steps['index'].geometry.availability,'exact')
    c('Privatepartialgraph',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
