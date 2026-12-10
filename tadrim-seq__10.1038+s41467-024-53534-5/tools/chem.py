"""Private TaDRIM-seq source-owned loaded stock, bridge and selected cellular workflow."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, revcomp, workflow_from_protocol_graph, workflow_panel
from nextera import ME_RC
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_model import role
PAGE_FILE = 'tadrim-seq.html'
TITLE='TaDRIM-seq: selected mammalian targeted RNA/DNA proximity preparation'
CTCF_ARCHIVE = DepositedReadLayout(
    'SRR24837574', (('Read 1', 150), ('Read 2', 150)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR24837574',
)

AUTHORITY='PublishedPMC11811046main69–71/169–193 and SI1SupplementaryNote1 originalPDF13–16 selectedsourceorderings/stocktables/downstream200nginput. Vazyme TruePrep TD501 V2 manual v6.2 informs the conditional library handoff.'
A=ME_RC+'T';B=revcomp(A)
F='CCTCGATAC'+'T'+'TGAGCTGAC';RBR='GTCAGC'+'T'+'CAAGTATCGAG'
SOURCE_ORDERINGS={'A':'5-phos-'+A,'B':'5-phos-'+B,'bridge_f':'[5APP]CCTCGATAC/iBIOdT/TGAGCTGAC','bridge_r':'[5Phos]GTCAGC/iBIOdT/CAAGTATCGAG'}
def oligo(seq,mod5='P'):
    s=Scene();s.strand('oligo',[Segment('source_whole',seq)],mod5=mod5);return s
def tte_adapter():
    s=Scene();s.strand('A',[Segment('A',A)],mod5='P');s.anneal('B',[Segment('B',B)],to='A',pair=('B','A'),mod5='P');return s
def bridge(*, ligated_rna=None, copied_rna=None):
    forward = [
        Segment('forward_overhang', F[:1]),
        Segment('forward_stem', F[1:], note='Internal biotin-dT at strand position 10'),
    ]
    scene = Scene()
    if ligated_rna is None:
        scene.strand('forward', forward, mod5='App')
    else:
        scene.strand('forward', [ligated_rna, *forward],
                     label='Representative RNA joined to the DNA bridge')
        scene.junction('forward', ligated_rna.name, forward[0].name, 'RNA 3′ → bridge 5′')
    reverse = [Segment('reverse_stem', RBR, note='Internal biotin-dT at strand position 7')]
    unpaired = ()
    if copied_rna is not None:
        copied_overhang = Segment('Copied forward overhang', revcomp(F[:1]), inferred=True)
        reverse.extend((copied_overhang, copied_rna))
        unpaired = (copied_rna.name,)
    scene.anneal('reverse', reverse, to='forward', pair=('reverse_stem', 'forward_stem'),
                 unpaired=unpaired, mod5='P')
    if copied_rna is not None:
        scene.junction('reverse', 'reverse_stem', copied_overhang.name, 'Extension from the bridge primer')
        scene.note('reverse', 'The illustrated cDNA is continuous with the primer. The RNA-copied length is unassigned.')
    return scene


def rna_geometry(*, inferred=True):
    view = Scene()
    view.strand('rna', [Segment('rna', '[RNA fragment]', placeholder=True, inferred=inferred)],
                label='INFERRED — selected RNA 3′ acceptor after PNK', mod3='OH')
    view.ligation_end('rna', 'rna', kind='single-strand', polarity='3-prime', owner='substrate')
    return view


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('cells','Sourceabout1millionK562cellsatselectedCTCFtargetingboundary; otherantibodies/celltypesnotmerged',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(k,label,kind,**kw),role)
    def cond(k,label):return inp(k,label,K.CONDITION,R.CONDITION)
    def nt(k,label):return inp(k,label,K.MOLECULAR,R.STRUCTURAL)
    def op(k,label,kind,ins=(),geometry=None,state=None,product='SourcecopresentDNA/RNA/reagentmixture with residual/unprocessedclasses untilphysicalworkup'):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state);kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Sourceoperationpositive; completehistoricalstockcomposition/priminggeometry/wholeproductsunassembled,notabsence.'
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Sourcephysicallyretainedpreparation; recovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Sourcephysicalworkupfractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),cond(k+'_condition',label)),(y,w));g.discard(w,'Sourcephysicalwashing,notperfectmolecularspecificity.');x=y
    # Independent, actual source TTE loading; not fresh enzyme/adapter re-additions at tagmentation.
    a=g.input('adapter_a','Source100uM5P-'+A,K.OLIGO,state=oligo(A));b=g.input('adapter_b','Source100uM5P-'+B,K.OLIGO,state=oligo(B));ab=g.product('annealed_ab','SourceequimolarA/Bprimer mixture',K.ADAPTER,state=tte_adapter());g.react('anneal_ab','Source75C15min60C10min50C10min40C10min25C30min',S.HYBRIDIZATION,((a,R.TEMPLATE),(b,R.STRUCTURAL),cond('anneal_buffer','Sourceannealingbuffer/thermalprogramme')),(ab,))
    selected_ab=g.product('ab3_5','Source3.5ulannealedadapterselected',K.ADAPTER,state=tte_adapter());abrem=g.product('ab_remainder','Untransferredannealedadapterstock;volume/fateunassigned',K.MOLECULAR);g.react('ab_split','Source3.5ulstockaliquot',S.SPLIT,((ab,R.TEMPLATE),),(selected_ab,abrem));g.mark_terminal(Terminal(abrem.id,Disposition.UNRESOLVED,'Actualsourceadapterstockremainder.'))
    pg=g.input('unloaded_pg','Source20ulpG-Tn5at500ng/ul',K.MOLECULAR);loaded=g.product('tte_stock','Source37.5ulTTEstock,exactloadingstoichiometry/freecomponentsunassembled',K.MOLECULAR);g.react('load_tte','Source20ulpGTn5+3.5ulprimer mix+14ulcouplingbuffer30C1h',S.BINDING,((pg,R.TEMPLATE),(selected_ab,R.STRUCTURAL),cond('coupling_buffer','Sourcecouplingbuffer')),(loaded,))
    tte=g.product('tte5','Source5ulTTEaliquot',K.MOLECULAR);tr=g.product('tte_remainder','Sourceuntransferrednominal32.5ulTTEstock,-20Cstored;laterfateunassigned',K.MOLECULAR);g.react('tte_split','Source5ulselectedfrom37.5ulTTEstock',S.SPLIT,((loaded,R.TEMPLATE),),(tte,tr));g.mark_terminal(Terminal(tr.id,Disposition.UNRESOLVED,'Storedstocknotre-addedlater.'))
    # Bridge forward phosphate is adenylated before reverse-strand annealing.
    f=g.input('bridge_f_precursor','Source6ul100uMforward5Phos CCTCGATAC/iBIOdT/TGAGCTGAC',K.OLIGO,state=oligo(F),chemical_state={'internal_biotin_dT':9,'written':'[5Phos]CCTCGATAC/iBIOdT/TGAGCTGAC'})
    fa=g.product('adenylated_f','Sourceforward5App,internalbiotinTretained;conversionyieldunassigned',K.OLIGO,state=oligo(F,'App'),chemical_state={'internal_biotin_dT':9});g.react('adenylate','Source120ulreaction:12ulbuffer/12ul1mMATP/6ulforward/12ulMth/78ulwater65C1h85C5min',S.CHEMICAL_CONVERSION,((f,R.TEMPLATE),inp('mth','SourceMthRNAligase'),nt('adenylation_atp','SourceATPadenylatecontribution'),cond('adenylation_buffer','Source5DNAadenylationbuffer')),(fa,))
    rb=g.input('bridge_r','Source6ul100uMreverse5PhosGTCAGC/iBIOdT/CAAGTATCGAG',K.OLIGO,state=oligo(RBR),chemical_state={'internal_biotin_dT':6,'written':SOURCE_ORDERINGS['bridge_r']});bs=g.product('annealed_bridge','Sourceannealedbiotinbridge;fullproductsunassembled',K.ADAPTER,state=bridge(),chemical_state={'forward_biotin_dT':9,'reverse_biotin_dT':6,'forward_5prime':'App','reverse_5prime':'P'});g.react('anneal_bridge','Sourceaddreverse/staged95Cto20Canneal',S.HYBRIDIZATION,((fa,R.TEMPLATE),(rb,R.STRUCTURAL),cond('bridge_anneal','SourceSI14thermalprogramme')),(bs,))
    ready=g.product('bridge_ready','Sourcecolumnpurifiedbridgeeluted50ul;quantitativerecoveryunassigned',K.ADAPTER,state=bridge(),chemical_state={'forward_biotin_dT':9,'reverse_biotin_dT':6,'forward_5prime':'App','reverse_5prime':'P'});bw=g.product('bridge_column_waste','Sourcebridgecolumnworkupfractions',K.WASTE);g.react('bridge_clean','SourceD4060oligocolumn/elute50ul',S.CLEANUP,((bs,R.TEMPLATE),cond('bridge_column','Sourceoligocleanconcentrator')),(ready,bw));g.discard(bw,'Sourcecolumnworkupfractions.')
    op('fix','Source1percentformaldehyde10minRT',S.CROSS_LINKING,(cond('formaldehyde','Sourceformaldehyde'),));op('fix_quench','Source.2Mglycine5min',S.QUENCHING,(cond('glycine','Sourceglycine'),));clean('fix_wash','Source3xPBS')
    op('nuclei','Source1mlTris/NaCl/.2percentNP40/PI/RNaseinhibitorice10min',S.PERMEABILIZATION,(cond('lysis_buffer','Sourcesmallmammaliancelllysisbuffer'),));clean('nuclei_wash','Source2500g3min4C/2x300ulwashA')
    op('antibody','Source10ugCTCFantibody4C2h',S.BINDING,(inp('ctcf','SourceCTCFAbab188408',K.SELECTION,R.SELECTION),cond('antibody_buffer','Sourceantibodybuffer/digitonin/EDTA/BSA')));clean('antibody_wash','Source5xwashA')
    op('target_bind','Sourceadd5ulpreparedTTEin500ulincubationbuffer4C1h',S.BINDING,((tte,R.STRUCTURAL),));clean('target_wash','Source5x300ultransposaseincubationbuffer')
    t=g.product('tag_template','Same-tubenuclearDNA/RNAcomponent',K.MOLECULAR);cat=g.product('retained_pg','RetainedloadedpGTn5catalystcomponent,notnewstock',K.CATALYST);ad=g.product('retained_ab','RetainedloadedA/Badaptercomponent,notnewstock',K.ADAPTER,state=tte_adapter());g.react('tag_components','Same-tubecomponentdeclarations,notphysicalfractionation',S.GENERIC,((x,R.TEMPLATE),),(t,cat,ad),changes_molecule=False);x=t
    op('tag','Source500ulbuffer+5ul1MMgCl237C1h',S.TAGMENTATION,((cat,R.CATALYST),(ad,R.STRUCTURAL),cond('tag_buffer','SourceMg/transposasebuffer')))
    op('tag_stop','Source500ul40mMEDTA',S.QUENCHING,(cond('edta','SourceEDTA'),));clean('tag_wash','Source2xPBS')
    op('sds','Source200ul.5percentSDS62C10min',S.PERMEABILIZATION,(cond('sds_buffer','SourceSDS'),));op('sds_quench','Source580ulwater+100ul10percentTriton37C15min',S.QUENCHING,(cond('triton','SourceTritonX100'),));clean('rnase_prepare','Source2xwashB')
    op('rnase','Source1.6ultenfolddilutedRNaseIf/500ulCutSmart37C3minice5min',S.DIGESTION,(inp('rnase_if','SourceRNaseIf'),));clean('rnase_pellet','Sourcecentrifuge/retainnuclei')
    rna_ends = rna_geometry()
    op('pnk', 'Prepare RNA ends with source T4 PNK and ATP', S.PHOSPHORYLATION,
       (inp('pnk_enzyme', 'Source T4 PNK and RNase inhibitor, 37 °C for 40 min'),
        nt('pnk_atp', 'Source 1 mM ATP phosphate donor')), state=rna_ends)
    clean('pnk_wash', 'Source two washes in wash buffer B', state=rna_ends)
    loaded_bridge = ready.state
    loaded_bridge.ligation_end('forward', 'forward_overhang', kind='single-strand',
                              polarity='5-prime', owner='adapter')
    attached = bridge(ligated_rna=role('RNA fragment', inferred=True))
    op('rna_ligate', 'INFERRED — attach the bridge to a representative RNA 3′ end', S.LIGATION,
       ((ready, R.STRUCTURAL), inp('rnl2', 'Source T4 RNA ligase 2 truncated'),
        cond('rna_lig_buffer', 'Source PEG, RNase inhibitor, Triton and ligation buffer')),
       AdapterLigationGeometry.known(
           'single-strand', x.state, loaded_bridge,
           statement='The source bridge 5′ App and a conditional RNA 3′ hydroxyl supply '
                     'the local ligation interface. The full occupied population remains open.'),
       state=attached)
    clean('rna_lig_wash', 'Wash nuclei to remove unligated bridge', state=attached)
    t = g.product('rt_template', 'Selected RNA–bridge template in the retained mixture',
                  K.MOLECULAR, state=x.state)
    p = g.product('retained_bridge_primer', 'Co-retained reverse bridge DNA primer component',
                  K.OLIGO, state=oligo(RBR),
                  chemical_state={'internal_biotin_dT': 6, 'written': SOURCE_ORDERINGS['bridge_r']})
    g.react('rt_components', 'Identify the primer within the retained bridge,'
            ' with no physical separation', S.GENERIC, ((x, R.TEMPLATE),), (t, p),
            changes_molecule=False)
    x = t
    retained_bridge = bridge(ligated_rna=role('RNA fragment', inferred=True),
                             copied_rna=role('cDNA extension, length unassigned', inferred=True))
    op('rt', 'Reverse-transcribe the RNA joined to the bridge', S.REVERSE_TRANSCRIPTION,
       ((p, R.STRUCTURAL), inp('mmlv', 'Source MMLV RNase H−'),
        nt('rt_nt', 'Source 0.5 mM dNTP mixture; per-base or total convention unassigned')),
       state=retained_bridge)
    clean('rt_wash', 'Wash nuclei three times after reverse transcription', state=retained_bridge)
    op('proximal_ligate', 'Resuspend washed nuclei for T4 DNA ligase proximity joining', S.PROXIMITY_LIGATION,
       (inp('dna_ligase', 'Source T4 DNA ligase'),
        cond('dna_lig_buffer', 'Source ATP/Triton/BSA ligation buffer')),
       AdapterLigationGeometry.unavailable(
           'The washed nuclei retain the RNA with its covalently attached forward bridge. '
           'The cDNA extension remains on the reverse bridge strand in this regional view. '
           'Other participating ends and proximity seals remain unresolved.', x.state),
       state=retained_bridge)
    op('reverse_crosslink','SourceproteinaseK/SDS65C3h800rpm',S.DEPROTEINIZATION,(inp('pk','SourceproteinaseK'),cond('pk_buffer','SourceTris/SDS/NaCl/EDTA')))
    clean('organic','SourceequivalentphenolchloroformIAA/MaxTractcollectupperaqueousfraction')
    op('carrier_add','SourceSIstep22add2ulGlycoBluecarrierbeforeprecipitation',S.GENERIC,(inp('glycoblue','Source2ulGlycoBluemolecularcarrier;concentrationandquantitativecarryoverunassigned',K.MOLECULAR,R.STRUCTURAL),),product='SourceaqueousDNA/RNApreparationplusGlycoBluecarrier;recovery/carryoverunassigned')
    clean('precipitate','Sourceglycoblue/acetate/isopropanol-80C30min/13000g15min2x75percentEtOH/elute50ul')
    op('gap_fill','SourceSI100ulgapfill:50ulDNA/10ulbuffer/8ul10mMdNTP/6ulT4pol/26ulwaterRT40min;main1mMlabelretainedasdiscrepancy',S.EXTENSION,(inp('t4pol','SourceT4DNApolymerase'),nt('gap_nt','SourceSI8ul10mMdNTP;main1mMlabeldiffers,conventionunassigned')));clean('gap_clean','SourceAMPure/elute50ul')
    reverse_stem, overhang_copy = retained_bridge.strands['reverse'].segs[:2]
    original_bridge = Segment('Retained reverse bridge and copied overhang',
                              reverse_stem.top + overhang_copy.top, inferred=True,
                              note='The original reverse bridge carries an internal biotin-dT.')
    contact_interval = Segment('DNA or RNA-derived contact interval', 'XXX...XXX', placeholder=True)
    cdna_interval = Segment('RNA-derived cDNA interval', 'XXX...XXX', placeholder=True)
    second_strand_view = Scene.duplex(
        [contact_interval, original_bridge, cdna_interval], on=original_bridge.name,
        label='INFERRED — retained bridge-containing DNA and cDNA',
    )
    second_strand_view.mark('top', original_bridge.name, 'Biotin-bearing bridge')
    op('second_strand', 'Synthesize second-strand cDNA from the gap-filled preparation',
       S.EXTENSION,
       (inp('second_strand_stock', '4 µL NEBNext Second Strand Synthesis Enzyme Mix'),
        cond('second_strand_buffer', '8 µL kit reaction buffer and 18 µL water added to '
             '50 µL gap-filled sample. Incubate at 16 °C for 1 h.')),
       product='Second-strand cDNA and other reaction components before bead cleanup; '
               'native extension boundaries and enzyme-mix composition unassigned',
       state=second_strand_view)
    clean('second_clean', 'Recover nucleic acid with AMPure XP and elute in 50 µL EB',
          state=second_strand_view)
    used=g.product('library200ng','Source200ngDNA-cDNAcomplexesselected',K.MOLECULAR,state=x.state);rem=g.product('complex_remainder','UntransferredDNA-cDNAstock;mass/fateunassigned',K.MOLECULAR);g.react('library_aliquot','Source200ngaliquot',S.SPLIT,((x,R.TEMPLATE),),(used,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferredstock.'));x=used
    stock = g.input("trueprep_stock", "TD501 TruePrep Tagment Enzyme Mix", K.MOLECULAR)
    td501 = g.product("trueprep_enzyme", "TruePrep tagmentation enzyme", K.CATALYST)
    adapter = g.product("trueprep_adapters", "Loaded TruePrep adapters", K.ADAPTER)
    g.react("trueprep_stock_components", "Identify enzyme and loaded adapters within one TruePrep stock",
            S.GENERIC, ((stock, R.STRUCTURAL),), (td501, adapter), changes_molecule=False)
    tagmentation_state = Scene.duplex([
        Segment('TruePrep adapter-bearing region', 'XXX...XXX', placeholder=True),
        *x.state.strands['top'].segs,
        Segment('Opposite TruePrep adapter-bearing region', 'XXX...XXX', placeholder=True),
    ], on=original_bridge.name, label='INFERRED — tagged class retaining the biotinylated bridge')
    tagmentation_state.mark('top', original_bridge.name, 'Biotin-bearing bridge')
    tagged = g.product("trueprep_product", "TruePrep-tagmented DNA preparation",
                       K.MOLECULAR, state=tagmentation_state, inferred=True, source=AUTHORITY)
    g.react("trueprep", "INFERRED — TruePrep-tag the 200 ng DNA–cDNA preparation",
            S.TAGMENTATION, ((x, R.TEMPLATE), (td501, R.CATALYST), (adapter, R.STRUCTURAL)),
            (tagged,))
    beads = g.input("trueprep_cleanup_beads", "TD501 reference fragmentation cleanup beads",
                    K.SELECTION)
    cleaned = g.product("trueprep_cleaned", "Purified TruePrep-tagmented DNA",
                        K.MOLECULAR, state=tagged.state, inferred=True, source=AUTHORITY)
    waste = g.product("trueprep_cleanup_waste", "Reference cleanup supernatant and washes",
                      K.WASTE)
    g.react("clean_trueprep", "INFERRED — clean up the TD501 tagmentation products",
            S.CLEANUP, ((tagged, R.TEMPLATE), (beads, R.SELECTION)), (cleaned, waste),
            changes_molecule=False)
    g.discard(waste, "The TD501 reference workflow purifies fragments before PCR.")
    bound = g.product("biotin_bound", "M280-retained biotin-bridge fragments for PCR",
                      K.MOLECULAR, state=cleaned.state, inferred=True, source=AUTHORITY)
    unbound = g.product("biotin_unbound", "Unretained M280 capture fraction", K.MOLECULAR)
    g.react("capture", "Enrich biotinylated bridge fragments on M280 beads before PCR",
            S.AFFINITY_CAPTURE, ((cleaned, R.TEMPLATE),
                                 inp("m280", "Streptavidin M280 beads", K.SELECTION, R.SELECTION)),
            (bound, unbound))
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED,
                             "The source does not assign further use to the unretained fraction."))
    index_stock = g.input("td501_index_pair", "TD501 reference index-primer pair",
                          K.MOLECULAR, inferred=True, source=AUTHORITY)
    forward = g.product("pcr_forward", "i5-side index primer (reference N5XX family)",
                        K.OLIGO, inferred=True)
    reverse = g.product("pcr_reverse", "i7-side index primer (reference N7XX family)",
                        K.OLIGO, inferred=True)
    g.react("index_primer_components", "Identify the two indexing oligos in the reference workflow",
            S.GENERIC, ((index_stock, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    ppm = g.input("td501_ppm", "TD501 reference PCR Primer Mix (PPM)",
                  K.MOLECULAR, inferred=True, source=AUTHORITY)
    p5 = g.product("pcr_universal_p5", "Universal P5 primer in reference PPM", K.OLIGO, inferred=True)
    p7 = g.product("pcr_universal_p7", "Universal P7 primer in reference PPM", K.OLIGO, inferred=True)
    g.react("ppm_components", "Identify both universal primers in the reference PPM",
            S.GENERIC, ((ppm, R.TEMPLATE),), (p5, p7), changes_molecule=False)
    pcr_source = "Vazyme TruePrep TD501/TD502/TD503 v6.2, p. 4, §2 PCR Enrichment"
    polymerase = g.input("pcr_preparation", "TD501 reference TruePrep Amplify Enzyme",
                         K.CATALYST, inferred=True, source=pcr_source)
    amplification_buffer = g.input("td501_amplification_buffer", "Reference 5× TruePrep Amplify Buffer (TAB)",
                                   K.CONDITION, inferred=True, source=pcr_source)
    g.declare_reviewed_scope(("td501_amplification_buffer",), pcr_source)
    retained_reporter = bound.state.strands["top"].segs[2]
    copied_bridge = Segment('PCR-copied bridge interval', retained_reporter.top, inferred=True)
    enriched_view = Scene.duplex([
        Segment('Unassigned enriched end one', 'XXX...XXX', placeholder=True),
        contact_interval, copied_bridge, cdna_interval,
        Segment('Unassigned enriched end two', 'XXX...XXX', placeholder=True),
    ], on=copied_bridge.name, label="INFERRED — copied bridge-containing reporter interval")
    enriched_view.note("top", "The occupied PCR sites and completed indexed ends are outside this view.")
    amplified = g.product("pcr_product", "PCR-enriched bridge-bearing library preparation",
                          K.MOLECULAR, state=enriched_view, inferred=True)
    g.react("pcr", "Amplify the M280-retained library precursor", S.PCR,
            ((bound, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (p5, R.STRUCTURAL), (p7, R.STRUCTURAL), (polymerase, R.CATALYST),
             (amplification_buffer, R.CONDITION)), (amplified,), source=pcr_source,
            geometry=PCRGeometry.unavailable(
                bound.state, reason="The TD501 v6.2 reference uses index primers and a universal P5/P7 primer mix. "
                                    "The study's selected primer bodies, indexes and exact "
                                    "binding geometry remain unresolved."))
    x = amplified
    clean("size_select", "Select enriched library fragments with AMPure XP beads", state=amplified.state)
    run_source = 'Published TaDRIM-seq, DNA library preparation, PCR Enrichment, and sequencing, PMC11811046 line 191'
    platform = g.input('hiseq_x_ten', 'Illumina HiSeq X Ten', K.CONDITION, source=run_source)
    lib = g.product('library', 'Size-selected TaDRIM DNA sequencing library', K.LIBRARY, state=x.state)
    g.react('load', 'Submit the size-selected library for paired-end acquisition',
            S.GENERIC, ((x,R.TEMPLATE),(platform,R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((platform.id, 'load', lib.id), run_source)
    g.sequence(lib,SequencingPlan(acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(CTCF_ARCHIVE,),
        read_uses={'Read 1': 'Analyze jointly with its mate to identify and map contact reporter ends.',
                   'Read 2': 'Analyze jointly with its mate to identify and map contact reporter ends.'},
        limitation='The paper reports paired 150-base reads on HiSeq X Ten. Complete indexed ends, loaded primer sites and native genomic junctions remain open. The mapped pairs represent proximity contacts.'))
    g.declare_reviewed_scope(
        ('bridge_f_precursor', 'adenylate', 'bridge_r', 'rna_lig_buffer', 'rnl2', 'rna_ligate',
         'rna_lig_wash_condition', 'rna_lig_wash', 'rt_components', 'mmlv', 'rt_nt', 'rt',
         'rt_wash_condition', 'rt_wash', 'dna_ligase', 'dna_lig_buffer', 'proximal_ligate'),
        'Published TaDRIM-seq, In situ ligation of DNA and RNA, PMC11811046 line 185. '
        'The printed bridge orders and stated wash, copy and ligation stages are covered. '
        'RT extent, occupied ends and sealed products remain open.',
    )
    g.declare_reviewed_scope(
        ('t4pol', 'gap_nt', 'gap_fill', 'second_strand_stock', 'second_strand_buffer', 'second_strand'),
        'Published TaDRIM-seq, Gap-filling and second-strand cDNA synthesis, PMC11811046 '
        'line 189 and detailed supplement. The dNTP discrepancy remains explicit and '
        'whole molecular topology is not established by this scope.',
    )
    g.declare_reviewed_scope((
        'ab_split', 'adapter_a', 'adapter_b', 'anneal_ab', 'anneal_buffer', 'coupling_buffer',
        'load_tte', 'tte_split', 'unloaded_pg', 'adenylation_atp', 'adenylation_buffer', 'mth',
        'anneal_bridge', 'bridge_anneal', 'bridge_clean', 'bridge_column',
    ), 'Published TaDRIM-seq Supplementary Note 1, targeted adapter and bridge stock preparation')
    g.declare_reviewed_scope((
        'cells', 'fix', 'formaldehyde', 'fix_quench', 'glycine', 'fix_wash', 'fix_wash_condition',
        'nuclei', 'lysis_buffer', 'nuclei_wash', 'nuclei_wash_condition', 'antibody', 'ctcf',
        'antibody_buffer', 'antibody_wash', 'antibody_wash_condition', 'target_bind', 'target_wash',
        'target_wash_condition', 'tag_components', 'tag', 'tag_buffer', 'tag_stop', 'edta',
        'tag_wash', 'tag_wash_condition', 'sds', 'sds_buffer', 'sds_quench', 'triton',
        'rnase_prepare', 'rnase_prepare_condition', 'rnase', 'rnase_if', 'rnase_pellet',
        'rnase_pellet_condition', 'pnk', 'pnk_enzyme', 'pnk_atp', 'pnk_wash', 'pnk_wash_condition',
    ), 'Published TaDRIM-seq Methods lines 171 and 181–185 and Supplementary Note 1, selected K562/CTCF route')
    g.declare_reviewed_scope((
        'reverse_crosslink', 'pk', 'pk_buffer', 'organic', 'organic_condition', 'carrier_add',
        'glycoblue', 'precipitate', 'precipitate_condition', 'gap_clean', 'gap_clean_condition',
        'second_clean', 'second_clean_condition', 'library_aliquot',
    ), 'Published TaDRIM-seq Methods lines 187–191 and Supplementary Note 1, recovery and allocation')
    g.declare_reviewed_scope((
        'trueprep_stock', 'trueprep_stock_components', 'trueprep', 'trueprep_cleanup_beads',
        'clean_trueprep', 'm280', 'capture', 'td501_index_pair', 'index_primer_components',
        'td501_ppm', 'ppm_components', 'pcr', 'pcr_preparation', 'size_select', 'size_select_condition',
    ), 'Published TaDRIM-seq Methods line 191 and Supplementary Note 1, with conditional Vazyme TD501 manual v6.2 components')
    g.add_source_item(SourceItem('pending','SourceSIgapfill8ul10mMdNTP/100ulversusmain1mMlabelpreserved;completehistoricalkits/sealedchimeras/readlandingunassembled.','Twopublishedoriginals,noconfirmedabsence.'));return g

def render_page():
    from page import head, info
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['pnk_wash_kept'].state
    retained = Workflow(MolecularState('Selected RNA acceptor', tuple(start.rows())), track_graph=False)
    for key, action, note in (
        ('rna_ligate_product', 'Attach the biotinylated bridge to the RNA',
         'An inferred RNA 3′ end joins the forward bridge.'),
        ('rt_product', 'Extend the reverse bridge into the RNA-derived cDNA',
         'The reverse strand retains the biotin-bearing bridge sequence as it copies the RNA.'),
        ('proximal_ligate_product', 'Join proximal molecular ends',
         'The retained RNA and cDNA stay attached to their respective bridge strands in this regional view. '
         'The partner and its complete seal remain open.'),
        ('second_strand_product', 'Copy the retained reporter into duplex DNA',
         'The inferred duplex retains the physical biotin-bearing bridge strand.'),
        ('biotin_bound', 'Retain the tagged reporter through biotin capture',
         'The library tagmentation and bead capture retain fragments carrying that bridge.'),
        ('library', 'Amplify and recover the bridge-containing library',
         'The copied bridge sequence stays in the library. Indexed primer sites remain open.'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label, note=note)
    title = 'TaDRIM-seq'
    return '\n'.join((
        head(title),
        '<main class="wrap"><h1>TaDRIM-seq</h1>',
        '<p><a href="01_tadrim-seq.html">Research notes</a></p>',
        info('Private preview of the selected mammalian preparation. The inferred local '
             'RNA–bridge junction illustrates a representative retained template. Complete '
             'proximity ligation and indexing geometry remain open.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, plan.read_lengths[role], 'One mate of the bridge-containing '
                      'contact reporter. Both mates feed junction classification and mapping.', 'include')
            for role in plan.acquired_roles
        ), 'The paper and GEO record GSM7457637 report 150 bases per mate on HiSeq X Ten. '
           'The matched K562 CTCF archive stores two fixed 150-base mates.'),
        info('The observed linker signature assigns the flanks. The RNA–DNA pattern combines the bridge '
             'with the targeted DNA adapter. The RNA–RNA pattern combines two bridge-derived tracts.'),
        '<h2>From RNA attachment to the contact reporter precursor</h2>',
        workflow_panel(retained),
        '<details><summary>Full nuclear preparation, enrichment and sequencing handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Linker patterns and archive evidence</summary>',
        info(f'Published RNA–DNA pattern A is <code>{F + B}</code>. '
             f'The RNA–RNA pattern is <code>{F + RBR + revcomp(F[:1])}</code>.'),
        info(f'<a href="{CTCF_ARCHIVE.source_url}">{CTCF_ARCHIVE.accession}</a> records fixed 150-base mates on HiSeq X Ten.'),
        '</details>',
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('FullpGTn5sourcepair',B,'AAGATGTGTATAAGAGACAG');c('BridgeFmodifiedTisbase',F,'CCTCGATACTTGAGCTGAC');c('BridgeRmodifiedTisbase',RBR,'GTCAGCTCAAGTATCGAG')
    c('NoChRDPETterminalTimport',F.endswith('GACT'),False)
    c('Loadedstockremainderretained',g.terminals['tte_remainder'].disposition,Disposition.UNRESOLVED)
    c('Tagmentusesproducedloadedcomponents',all(g.producer_of(p.material)is not None for p in g.steps['tag'].inputs if p.role in{R.CATALYST,R.STRUCTURAL}),True)
    c('RTprimercomesfromexistingbridge',g.producer_of('retained_bridge_primer').id,'rt_components')
    c('RT receives the retained covalent RNA–bridge view',
      g.materials['rt_template'].state is g.materials['rna_ligate_product'].state, True)
    copied_strand = g.materials['rt_product'].state.strands['reverse']
    c('The bridge primer extends across the forward overhang on the same strand',
      tuple(part.top for part in copied_strand.segs[:2]), (RBR, revcomp(F[:1])))
    c('RNAacceptorclassdefaults inferred',rna_geometry().strands['rna'].segs[0].inferred,True)
    c('CapturebeforePCR',g.steps['pcr'].inputs[0].material,'biotin_bound')
    c("Library-stage tagmentation takes the study’s selected 200 ng aliquot",
      g.steps["trueprep"].inputs[0].material, "library200ng")
    c("M280 capture receives the purified reference tagmentation products",
      g.steps["capture"].inputs[0].material, "trueprep_cleaned")
    bridge_fragment, = (part for part in g.materials['biotin_bound'].state.strands['top'].segs
                        if part.name == 'Retained reverse bridge and copied overhang')
    read_fragment, = (part for part in g.materials['library'].state.strands['top'].segs
                     if part.name == 'PCR-copied bridge interval')
    c('Library retains the captured bridge sequence through amplification and size selection',
      read_fragment.top, bridge_fragment.top)
    c('Actual200ngstockremainder',g.terminals['complex_remainder'].disposition,Disposition.UNRESOLVED)
    c('Molecularcarrierprecedesprecipitation',g.steps['precipitate'].inputs[0].material=='carrier_add_product'and any(p.material=='glycoblue'and p.role==R.STRUCTURAL for p in g.steps['carrier_add'].inputs),True)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-024-53534-5_PMC11811046.xml.txt'
    if have(c,Source(path,'https://doi.org/10.1038/s41467-024-53534-5')):
        text=path.read_text();c('OriginalwholeA',A in text,True);c('OriginalwholeB',B in text,True);c('OriginalwholebridgeF',SOURCE_ORDERINGS['bridge_f']in text,True);c('OriginalwholebridgeR',SOURCE_ORDERINGS['bridge_r']in text,True)
    archive = Source(path.parent / 'sra-SRX20601942-full.xml', CTCF_ARCHIVE.source_url)
    if have(c, archive):
        record = ET.parse(archive.path)
        run = record.find(f".//RUN[@accession='{CTCF_ARCHIVE.accession}']")
        c('Matched archive stores fixed mates for the selected HiSeq preparation',
          (record.findtext('.//INSTRUMENT_MODEL'),
           [(int(read.get('average')), float(read.get('stdev')))
            for read in run.findall('./Statistics/Read')]),
          ('HiSeq X Ten', [(length, 0) for _, length in CTCF_ARCHIVE.reads]))
    c('Privateincompletegraph',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
