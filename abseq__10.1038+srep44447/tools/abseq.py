"""Source-scoped original Shahi Abseq, not a BD kit or CITE-style RT recipe."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
import seqprimers as sp
from assembly_geometry import UnresolvedOverlapExtension
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, feature, panel, protocol_graph_panels
from pcr import PCRGeometry
from protocol_graph import (MolecularRelation, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    SequencingPlan, Terminal, Disposition, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from protocol_views import assemble_page
from page import head, caveat

PAGE_FILE='abseq.html'
SOURCE='https://doi.org/10.1038/srep44447; Results Microfluidic workflow/Bioinformatic workflow; Methods'
P5_PRIMER=il.P5[:20]
P7_PRIMER=il.P7
PROBE_3TAQ1=il.INDEX2_PRIMER_RC[:23]
FILTER_HOMOLOGY='GCAGTGGTATCAACGCAGAG'
ANTIBODY_IDENTITIES={'CD3':'TTATAAC','CD19':'TTAATTG'}
UMI_NT=8

# Only the source-declared identity-bearing components are represented here.
# Their polymer order, flanks and full strand boundaries are NOT reconstructed.
def identity_components():
    sc=Scene()
    sc.strand('antibody identity',[Segment('CD3 identity',ANTIBODY_IDENTITIES['CD3'],
        feature=feature('abseq.antibody','feature_barcode','fixed'))],label='CD3 tag component')
    sc.strand('CD19 identity',[Segment('CD19 identity',ANTIBODY_IDENTITIES['CD19'],feature=feature('abseq.antibody','feature_barcode','fixed'))],label='Alternative CD19 tag component; not joined to CD3')
    sc.strand('umi',[Segment('UMI','N'*UMI_NT,'umi',placeholder=True,
        feature=feature('abseq.umi','umi','random'))],label='UMI component')
    sc.note('umi','Separate components: positions and complete tag strand are unresolved in this pass')
    return sc

def primer_scene():
    sc=Scene()
    sc.strand('p5',[Segment('source P5 primer',P5_PRIMER)],label='P5 primer')
    sc.strand('p7',[Segment('source P7 primer',P7_PRIMER)],label='P7 primer')
    sc.strand('analytical probe',[Segment('source 3Taq1 sequence',PROBE_3TAQ1)],
              label='FAM-conjugated analytical 3Taq1 probe')
    sc.note('analytical probe', 'Reported target is shared homology. Label attachment site and '
                               'exact occupied interval are unresolved.')
    return sc


def supplies(g,key,label):
    stock=g.input(key,label,K.MOLECULAR)
    enzyme=g.product(key+'_enzyme','Actual polymerase class from '+label,K.CATALYST)
    nts=g.product(key+'_nts','Actual nucleotide class from the same source supplies; no fresh extra dose',K.MOLECULAR)
    buffer=g.product(key+'_buffer','Actual copresent reaction-buffer class; formulation unassembled',K.CONDITION)
    g.react(key+'_inventory','Copresent source supply classes; not physical separation or independently added doses',S.GENERIC,((stock,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
    return enzyme,nts,buffer

def barcode_component():
    return Segment('unplaced cell barcode and priming flanks',
                   '[random barcode and flanks]', placeholder=True,
                   feature=feature('abseq.cell', 'cell_barcode', 'random'))


def soe_contributors(lysate, barcode):
    view = deepcopy(lysate)
    view.strand('cell barcode', barcode.strands['clonal barcode'].segs,
                label='Independent clonal barcode class; strand order unresolved')
    return view


def linked_product_view(label="Representative linked duplex region from Figure 1d"):
    """Regional arrangement from Figure 1d for a selected CD3 product."""
    barcode = Segment('Cell barcode', 'NNNNNNNNNN', placeholder=True, inferred=True,
                      note='Illustrative width; the paper also uses eight-N notation.',
                      feature=feature('abseq.cell', 'cell_barcode', 'random'))
    homology = Segment('Shared interval', 'N' * 20, placeholder=True, inferred=True,
                       note='Illustrative span from 59 + 100 − 139 bp. Native sequence is unassigned.')
    tag = Segment('CD3 identity', ANTIBODY_IDENTITIES['CD3'], inferred=True,
                  feature=feature('abseq.antibody', 'feature_barcode', 'fixed'))
    umi = Segment('UMI', 'N' * UMI_NT, placeholder=True, inferred=True,
                  feature=feature('abseq.umi', 'umi', 'random'))
    return Scene.duplex(
        [barcode, homology, tag, umi],
        label=label,
    )


def protocol_graph():
    g=ProtocolGraph('Abseq — original droplet SOE-PCR branch',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Actual Jurkat/Raji cell population for surface-protein measurement; mixing proportions unassigned',K.BIOLOGICAL,primary=True)
    conjugates=g.input('conjugates','Purified antibody–DNA conjugates: 5′ thiol oligos linked with SM(PEG)6; protein/DNA complex, not pure DNA',K.MOLECULAR,chemical_state={'source_components':'CD3/CD19 antibody proteins and thiol-modified DNA reporters with SM(PEG)6 linkage; whole tag bodies/stoichiometry unassembled'})
    stained=g.product('stained','Antibody-DNA bound cells plus excess conjugates',K.MOLECULAR)
    g.react('stain','Block/Fc-block and stain cells with conjugated antibodies on ice',S.BINDING,
        ((cells,R.TEMPLATE),(conjugates,R.STRUCTURAL),(g.input('blocking_mix','Actual prepared blocking buffer contributions: FBS/goat/mouse serum proteins and salmon-sperm dsDNA; stock allocations unassigned',K.MOLECULAR),R.STRUCTURAL),(g.input('fc_block','Actual 2.5 µg Fc Block contribution; source prepared protein reagent',K.MOLECULAR),R.STRUCTURAL)),(stained,))
    wash=g.input('facs_buffer','Actual FACS buffer PBS/2% FBS protein-carrier contributions; five 1 ml washes',K.MOLECULAR)
    washed=g.product('washed','Washed DNA-labeled cells',K.MOLECULAR)
    unbound=g.product('unbound','Unbound conjugates in washes',K.WASTE)
    g.react('wash','Remove unbound conjugates by cell washing',S.CLEANUP,
        ((stained,R.TEMPLATE),(wash,R.STRUCTURAL)),(washed,unbound))
    g.discard(unbound,'Removed with cell-staining washes')
    pk=g.input('proteinase','Actual proteinase K contribution at 1.5 µg/µl in source lysis stream',K.CATALYST)
    released=g.product('released','Antibody DNA tags released in single-cell lysate droplets',
                       K.MOLECULAR,state=identity_components())
    g.react('proteolyse','Protease lysis/tag release at 55°C for 30 min',S.DEPROTEINIZATION,
        ((washed,R.TEMPLATE),(pk,R.CATALYST),(g.input('lysis_environment','Source 100 mM Tris/2% Tween20; cell stream resuspended in 100 µl FACS buffer with 17% Optiprep; coflow droplet interface unassembled',K.CONDITION),R.CONDITION),(g.input('droplet_oil','Actual HFE7500/PEG-PFPE oil/surfactant contributions for cell droplets; no genome-derived material implied',K.MOLECULAR),R.STRUCTURAL)),(released,))
    heat=g.input('heat','95°C for 15 min',K.CONDITION)
    inactive=g.product('inactive','Cell-lysate droplets with protease heat-inactivated',
                       K.MOLECULAR,state=released.state)
    g.react('heat_inactivate','Inactivate proteinase K before PCR',S.THERMAL_TREATMENT,
        ((released,R.TEMPLATE),(heat,R.CONDITION)),(inactive,))
    barcode_template_view = Scene()
    barcode_template_view.strand(
        'barcode template', [barcode_component()])
    randomer=g.input('barcode_template','Actual dilute random cell-barcode templates with flanks; ~1 template per10 droplets, blank/multiple-template classes not quantified here',K.OLIGO,state=barcode_template_view,chemical_state={'unpositioned_identifier':feature('abseq.cell','cell_barcode','random',note='Source10mer versus8N notation unresolved; no exact width or full strand assigned')})
    barcode_forward=g.input('barcode_forward','Forward primer for clonal barcode amplification; exact sequence unassigned',K.OLIGO)
    barcode_reverse=g.input('barcode_reverse','Reverse primer for clonal barcode amplification; exact sequence unassigned',K.OLIGO)
    barcode_polymerase,barcode_nt,barcode_buffer=supplies(g,'barcode_polymerase','Actual barcode-PCR aggregate supplies; stock packaging/formulation unassigned')
    barcode_view = Scene()
    barcode_view.strand('clonal barcode', [barcode_component()],
                        label='Cell-barcode contributor with unresolved flanks')
    barcode = g.product('clonal_barcode', 'Clonal barcode-containing droplet class',
                        K.MOLECULAR, state=barcode_view)
    g.react('barcode_pcr','Amplify dilute single barcode molecules in droplets',S.PCR,
        ((randomer,R.TEMPLATE),(barcode_forward,R.STRUCTURAL),(barcode_reverse,R.STRUCTURAL),(barcode_polymerase,R.CATALYST),(barcode_nt,R.STRUCTURAL),(barcode_buffer,R.CONDITION)),(barcode,),
        geometry=PCRGeometry.unavailable(randomer.state,reason='Shahi et al., Results and Figure 4a: a synthetic single-strand randomer is flanked by priming sequences. '
                'Lan et al. (10.1038/ncomms11784), Methods, Barcode emulsion, uses a 15-base randomer and '
                'its own flanking primer orders. Their identity in the Shahi reaction is unresolved.'))
    merged_state = soe_contributors(inactive.state, barcode.state)
    pool=g.product('merged','Mother droplets after source electrocoalescence and mixing; productive lineage shown, occupancy/incorrect mergers unassembled',
                   K.MOLECULAR, state=merged_state)
    reagent,soe_nt,soe_buffer=supplies(g,'soe_reagents','Actual Platinum Multiplex PCR Master Mix allocation in source reagent droplets')
    tween=g.input('soe_tween','Actual 2% w/v Tween20 additive, separate from prepared master mix',K.MOLECULAR)
    peg=g.input('soe_peg','Actual 2% w/v PEG6000 additive, separate from prepared master mix',K.MOLECULAR)
    p5=g.input('p5','Source-written P5 primer for SOE-PCR droplets',K.OLIGO,
               state=Construct([Segment('P5',P5_PRIMER)]))
    p7=g.input('p7','Source-written P7 primer for SOE-PCR droplets',K.OLIGO,
               state=Construct([Segment('P7',P7_PRIMER)]))
    g.react('droplet_merge','Electrocoalesce one lysate and one clonal barcode droplet with PCR reagents',S.POOL,
        ((inactive,R.TEMPLATE),(barcode,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),
         (reagent,R.CATALYST),(soe_nt,R.STRUCTURAL),(soe_buffer,R.CONDITION),
         (tween,R.STRUCTURAL),(peg,R.STRUCTURAL)),(pool,),changes_molecule=False)
    daughters = tuple(
        g.product(f'daughter_{i}', f'Physical daughter portion {i} of the mixed mother droplet',
                  K.MOLECULAR, state=pool.state)
        for i in range(1, 5)
    )
    daughter_stocks = tuple(
        g.product(f'daughter_stock_{i}', f'PCR reagent portion in daughter {i}', K.MOLECULAR)
        for i in range(1,5)
    )
    g.react('split_four','Split the mixed mother droplets before cycling',S.SPLIT,
            ((pool,R.TEMPLATE),),
            (*daughters,*daughter_stocks),changes_molecule=False)
    exchange_source = ('Shahi et al., Published Methods, Droplet SOE-PCR and Droplet formation, '
                       'and Figure 4b for the daughters entering the PCR workflow')
    fc40 = g.input('soe_fc40_oil', 'FC40 fluorinated oil with PEG-PFPE surfactant',
                   K.CONDITION, source=exchange_source)
    exchanged = tuple(
        g.product(f'cycled_input_{i}', f'Daughter {i} in the PCR oil phase', K.MOLECULAR, state=daughter.state)
        for i, daughter in enumerate(daughters, 1)
    )
    exchanged_stocks = tuple(
        g.product(f'cycled_stock_{i}', f'PCR reagent portion retained after oil exchange in daughter {i}',
                  K.MOLECULAR)
        for i in range(1,5)
    )
    removed_oil = g.product('removed_carrier_oil', 'Former emulsion oil removed during exchange',
                            K.WASTE)
    g.react('exchange_soe_oil', 'Exchange the carrier oil before cycling the daughter droplets',
            S.CLEANUP, (*((daughter, R.TEMPLATE) for daughter in daughters),
                        *((stock, R.STRUCTURAL) for stock in daughter_stocks), (fc40, R.CONDITION)),
            (*exchanged, *exchanged_stocks, removed_oil), changes_molecule=False, source=exchange_source)
    g.discard(removed_oil, 'Separated external oil. The four aqueous droplet lineages continue.')
    g.declare_reviewed_scope(('soe_fc40_oil', 'exchange_soe_oil'), exchange_source)
    cycling = g.input('soe_thermal_programme', 'Published 11-cycle SOE-PCR programme',
                      K.CONDITION, source=exchange_source)
    g.declare_reviewed_scope((cycling.id,), exchange_source)
    linked_daughters = []
    tag_view = inactive.state
    for i, (daughter, stock) in enumerate(zip(exchanged, exchanged_stocks), 1):
        daughter_p5 = g.product(f'soe_p5_{i}', 'P5 already present in this daughter', K.OLIGO, state=p5.state)
        daughter_p7 = g.product(f'soe_p7_{i}', 'P7 already present in this daughter', K.OLIGO, state=p7.state)
        daughter_enzyme = g.product(f'soe_enzyme_{i}', 'Polymerase already present in this daughter', K.CATALYST)
        daughter_nt = g.product(f'soe_nt_{i}', 'Nucleotides already present in this daughter', K.MOLECULAR)
        inventory = f'identify_daughter_reagents_{i}'
        g.react(inventory, f'Identify the PCR mixture in daughter {i}', S.GENERIC,
                ((stock,R.TEMPLATE),),(daughter_p5,daughter_p7,daughter_enzyme,daughter_nt),
                changes_molecule=False,source=exchange_source)
        g.declare_reviewed_scope((inventory,),exchange_source)
        residual_enzyme = g.product(f'soe_carried_enzyme_{i}', 'Polymerase carried into the overlap-extension phase',
                                    K.CATALYST)
        antibody_copy = g.product(f'soe_antibody_{i}', f'Antibody-tag contributor in daughter {i}', K.MOLECULAR, state=tag_view)
        barcode_copy = g.product(f'soe_barcode_{i}', f'Cell-barcode contributor in daughter {i}', K.MOLECULAR, state=barcode_view)
        g.react(f'soe_{i}', f'Begin SOE-PCR within daughter {i}', S.PCR,
                ((daughter,R.TEMPLATE),(daughter_p5,R.STRUCTURAL),(daughter_p7,R.STRUCTURAL),
                 (daughter_enzyme,R.CATALYST),(daughter_nt,R.STRUCTURAL),(cycling,R.CONDITION)),
                (antibody_copy, barcode_copy, residual_enzyme), source=exchange_source,
                geometry=PCRGeometry.unavailable(
                    daughter.state, reason='Complete contributing strand orders and primer placements remain unresolved.'))
        linked = g.product(f'linked_{i}', f'Linked SOE products in daughter {i}', K.MOLECULAR,
                           state=linked_product_view(f"Daughter {i}: representative linked duplex region"),
                           inferred=True)
        g.react(f'extend_soe_{i}', f'INFERRED — illustrate linked DNA after overlap extension in daughter {i}',
                S.EXTENSION, ((antibody_copy,R.TEMPLATE),(barcode_copy,R.STRUCTURAL),(residual_enzyme,R.CATALYST)),
                (linked,), geometry=UnresolvedOverlapExtension(
                    antibody_copy.id, barcode_copy.id,
                    'Shahi et al., Results and Figure 1d: the 59 bp tag and 100 bp cell-barcode '
                    'contributors have common homology and yield a reported 139 bp linked product. '
                    'The exact overlap and its full product geometry are unresolved.'),
                relations=(MolecularRelation.OVERLAP_EXTENSION,))
        g.declare_overlap_product(linked)
        g.declare_reviewed_scope((f'soe_{i}', f'extend_soe_{i}', linked.id), SOURCE)
        linked_daughters.append(linked)
    breaker = g.input('emulsion_breaker', 'Perfluorooctanol and centrifugation', K.CONDITION)
    combined = Scene()
    for i, daughter in enumerate(linked_daughters, 1):
        top = daughter.state.strands["top"]
        bottom = daughter.state.strands["bottom"]
        strand = f"daughter {i} top"
        combined.strand(strand, top.segs, label=top.label)
        combined.anneal(f"daughter {i} bottom", bottom.segs, to=strand,
                        pair=(bottom.segs[-1].name, top.segs[0].name), label=bottom.label)
    aqueous = g.product('aqueous', 'Combined aqueous DNA after emulsion break',
                        K.MOLECULAR, state=combined)
    oil = g.product('recovery_oil', 'Separated oil and emulsion material', K.WASTE)
    g.react('break_emulsion', 'Break the cycled droplets and collect the aqueous phase', S.EXTRACTION,
            tuple((x,R.TEMPLATE) for x in linked_daughters) + ((breaker,R.CONDITION),),
            (aqueous,oil), changes_molecule=False)
    g.discard(oil,'Oil phase separated before column purification')
    column = g.input('column','Zymo DNA Clean & Concentrator',K.SELECTION)
    recovered = g.product('recovered','Column-recovered DNA', K.MOLECULAR, state=aqueous.state)
    column_waste = g.product('column_waste','Unretained column material',K.WASTE)
    g.react('recover','Purify the recovered aqueous DNA on a column',S.CLEANUP,
            ((aqueous,R.TEMPLATE),(column,R.SELECTION)),(recovered,column_waste))
    g.discard(column_waste,'Unretained material and washes from the column')
    exo=g.input('exo','Exonuclease I',K.CATALYST)
    treated=g.product('treated','Linked DNA after unlinked ssDNA tag digestion',K.MOLECULAR,state=recovered.state)
    g.react('exo_digest','Digest remaining unlinked ssDNA antibody tags',S.DIGESTION,
        ((recovered,R.TEMPLATE),(exo,R.CATALYST)),(treated,))
    bulk_pol,bulk_nt,bulk_buf=supplies(g,'bulk_supplies','Actual bulk-PCR aggregate supplies; exact formulation/stock counts not assigned from SOE conditions')
    bulk_f=g.input('bulk_forward','Actual bulk forward primer class; whole order unassigned for this stage',K.OLIGO)
    bulk_r=g.input('bulk_reverse','Actual bulk reverse primer class; whole order unassigned for this stage',K.OLIGO)
    library=g.product('library','Bulk-amplified Abseq stock with the linked-product region shown',
                      K.LIBRARY,state=treated.state,inferred=True)
    bulk_source = 'Shahi et al., Published Results, Droplet microfluidic barcoding (PMC5349531 line 76)'
    g.react('bulk_pcr','Amplify the Exonuclease I-treated linked DNA in bulk',S.PCR,
        ((treated,R.TEMPLATE),(bulk_f,R.STRUCTURAL),(bulk_r,R.STRUCTURAL),(bulk_pol,R.CATALYST),(bulk_nt,R.STRUCTURAL),(bulk_buf,R.CONDITION)),(library,), source=bulk_source,
        geometry=PCRGeometry.unavailable(treated.state,reason='The column-recovered and Exonuclease I-treated linked duplex region enters this second PCR. '
                   'The bulk primer orders, occupied contacts and reaction conditions remain open.'))
    qubit = g.product('qubit_qc', 'Qubit fluorescence quantification aliquot', K.QC)
    bioanalyzer = g.product('bioanalyzer_qc', 'Bioanalyzer library characterization aliquot', K.QC)
    qpcr = g.product('qpcr_qc', 'qPCR quantification aliquot', K.QC)
    stock=g.product('final_stock','Library stock after actual analytical allocations',
                    K.LIBRARY,state=library.state,inferred=True)
    g.react('final_qc_allocate', 'Allocate aliquots for library QC and quantification',
            S.SPLIT, ((library, R.TEMPLATE),), (qubit, bioanalyzer, qpcr, stock),
            changes_molecule=False)
    qc_source = "Shahi et al., published Methods, NGS sample preparation and qualification, PMC5349531"
    for key, aliquot, assay in (
        ("qubit",qubit,"Qubit dsDNA HS fluorescence quantification"),
        ("bioanalyzer",bioanalyzer,"Agilent High Sensitivity DNA library sizing"),
        ("qpcr",qpcr,"NEBNext Library Quant Kit qPCR"),
    ):
        instrument = g.input(key + "_assay", assay, K.CONDITION, source=qc_source)
        result = g.product(key + "_analysis_result", assay + " result", K.QC)
        step = "measure_" + key
        g.react(step, assay, S.GENERIC, ((aliquot,R.TEMPLATE),(instrument,R.CONDITION)), (result,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, "Independent analytical result."))
        g.declare_reviewed_scope((instrument.id,step),qc_source)
    load=g.product('sequenced','Actual selected 15 pM MiSeq loading allocation',K.LIBRARY,
                   state=stock.state,inferred=True)
    rest=g.product('library_stock','Untransferred prepared library stock; amount unassigned',K.LIBRARY,
                   state=stock.state,inferred=True)
    g.react('load_allocate','Actual sequencing loading contribution',S.SPLIT,((stock,R.TEMPLATE),),(load,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source stock'))
    g.sequence(load,SequencingPlan(acquired_roles=('Read 1',),read_lengths={'Read 1':50},
        read_uses={'Read 1':'extract'},
        limitation='Article specifies MiSeq v2 single-read 50-cycle sequencing, but exact primer site and per-cycle antibody/UMI/cell-barcode spans are not reconstructed.'))
    g.declare_reviewed_scope(('cells','conjugates','stain','stained','facs_buffer','washed','unbound','wash',
        'proteinase','released','proteolyse','heat','inactive','heat_inactivate','barcode_template',
        'barcode_forward','barcode_reverse','barcode_polymerase','clonal_barcode','barcode_pcr','merged','soe_reagents',
        'droplet_merge','p5','p7','emulsion_breaker','break_emulsion','column','recovered','column_waste','recover','exo',
        'treated','exo_digest','library','bulk_pcr'),SOURCE)
    g.annotate(SourceDiscrepancy(target='barcode_template',title='Cell-barcode width differs within the article',
        claims=(SourceClaim('Published Results, barcode-emulsion generation and bioinformatics','Random 10-mers; cell barcodes described as 10 bp.'),
                SourceClaim('Published Methods, Bioinformatics','Cell Barcodes printed as NNNN NNNN (eight N characters).'),
                SourceClaim('Original archived Figure 5f, example cell barcodes',
                            'The plotted example cell-barcode labels each have ten bases.')),
        model_choice='No exact cell-barcode length or full molecule is assigned in this model.',
        evidence='The original Figure 5f image confirms ten-base example labels, while the Methods notation remains eight N characters.',
        uncertainty='Whether the Methods notation is abbreviated or represents a different barcode construct remains unresolved.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    g.declare_reviewed_scope(('blocking_mix', 'fc_block', 'lysis_environment', 'droplet_oil', 'barcode_polymerase_inventory', 'soe_reagents_inventory', 'soe_tween', 'soe_peg', 'split_four', 'bulk_supplies', 'bulk_supplies_inventory', 'bulk_forward', 'bulk_reverse', 'final_qc_allocate', 'load_allocate', 'sequenced'),'Same publishedPMC5349531 Methods132/140/144 and Results68–82: source molecular carriers/PCR supply classes/four actual pre-PCR daughter portions/analytical and15pM loading allocations. Array inventory views are not fresh duplicate doses; bulk formulation/primers unassembled.')
    return g.require_publishable()

def render_page():
    g = protocol_graph()
    plan = g.sequencing['sequenced']
    readout = sp.read_spec_table(
        (sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                      'Antibody identity, cell barcode and UMI', plan.read_uses['Read 1']),),
        'The reported MiSeq v2 single-read run counts antibody tags by cell. UMI counts '
        'remove duplicate copies. Exact cycle spans and primer landing remain unresolved.')
    return assemble_page(g,(head('Abseq — original droplet protein reporters'),'<main class="wrap" data-protocol-complete="true"><h1>Abseq</h1><p>DNA-tagged antibodies report cell-surface proteins. Droplet SOE-PCR physically links reporter identity and UMI material to a clonal cell barcode.</p><p><a href="https://doi.org/10.1038/srep44447">Shahi et al. (2017)</a> · <a href="01_abseq.html">Research note</a></p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>', readout,
        panel(g.materials['linked_1'].state.rows(), cls='long',
              caption='INFERRED — the retained reporter region joins the cell barcode, '
                      'antibody identity and UMI. The CD3 identity is the drawn example. '
                      'The shared interval is symbolic, and the exact sequencing-primer '
                      'landing remains open.'),
        caveat('The Results and Figure 5f show ten-base cell barcodes. The Methods use '
               'eight N characters. The exact study preparation width remains open.'),
        '</section>',
        '<h2>From the droplet to the sequenced reporter</h2>',
        '<p>Overlap-extension PCR in one daughter droplet links the cell barcode to '
        'that cell’s antibody tags. After the daughter fractions are combined, Exonuclease I '
        'removes unlinked single-stranded tags. Bulk PCR amplifies the retained reporter '
        'for the single-end run. The complete overlap and bulk-PCR primers remain unresolved.</p>',
        protocol_graph_panels(g, cls='long', collapse_precursors=True,
                              first_view=(('linked_1', 'cycled_input_1'),
                                          ('treated', 'recovered'),
                                          ('library', 'treated'))),
        '<details><summary>Cell-barcode width evidence</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '<details><summary>Preparation conditions and reference components</summary>',
        '<h2>Preparation</h2><ol><li>Block and stain Jurkat/Raji cells with purified antibody–DNA complexes, then wash away unbound material.</li><li>Lyse in proteinase-K droplets, heat-inactivate the protease and separately prepare a dilute clonal-barcode emulsion.</li><li>Merge lysate, barcode and reagent droplets; mix and split each mother droplet into four actual portions before 11 cycles of SOE-PCR.</li><li>Break the emulsion, recover DNA, digest unlinked ssDNA with ExoI and carry out source-positive bulk PCR with its detailed supplies left unassigned.</li><li>Allocate Qubit/Bioanalyzer/qPCR material and sequence a 15 pM library contribution on MiSeq v2: single-read 50 cycles.</li></ol>',
        '<h2>Known components</h2>',panel(identity_components().rows(),caption='Source identity components displayed separately; CD3/CD19 alternatives and random eight-base UMI do not reconstruct full tag order'),panel(primer_scene().rows(),caption='Printed P5 and P7 primers for SOE analysis (20 and 24 bases). Native occupied sites and bulk-PCR primer orders remain open.'),
        '<p>The FAM 3Taq1 probe and computational filtering motif are distinct reported sequences. '
        'The overlap sequence remains unresolved.</p>', '</details></main>'))

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('No reverse transcription substituted for DNA SOE-PCR',any(x.kind is S.REVERSE_TRANSCRIPTION for x in g.steps.values()),False)
    c('Proteinase is inactivated upstream of droplet merger',g.steps['droplet_merge'].inputs[0].material,'inactive')
    c('Source disagreement keeps the barcode template symbolic',
      g.materials['barcode_template'].state.strands['barcode template'].segs[0].placeholder,True)
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name/'srep44447_PMC5349531.xml.txt'
    if source.exists():
        text=''.join(source.read_text().split())
        for seq in (P5_PRIMER,P7_PRIMER,PROBE_3TAQ1,FILTER_HOMOLOGY):c('Source transcription '+seq,seq in text)
    else:c.skip('Source transcription','External article unavailable')
    c('Conjugates are protein/DNA complexes',g.materials['conjugates'].kind,K.MOLECULAR)
    molecular_outputs = [key for key in g.steps['split_four'].outputs if g.materials[key].state]
    c('Four molecular daughter portions exist before PCR', molecular_outputs,
      [f'daughter_{i}' for i in range(1,5)])
    for i in range(1, 5):
        c(f'SOE uses daughter {i} after the oil exchange',
          g.steps[f'soe_{i}'].inputs[0].material, f'cycled_input_{i}')
        c(f'Overlap uses polymerase carried from PCR in daughter {i}',
          g.producer_of(g.steps[f'extend_soe_{i}'].inputs[2].material).id, f'soe_{i}')
        c(f'Overlap stays in daughter {i}', tuple(port.material for port in g.steps[f'extend_soe_{i}'].inputs[:2]),
          (f'soe_antibody_{i}', f'soe_barcode_{i}'))
    c('Aqueous fractions meet at emulsion break',
      tuple(port.material for port in g.steps['break_emulsion'].inputs if port.role is R.TEMPLATE),
      tuple(f'linked_{i}' for i in range(1, 5)))
    c("Loading preserves the typed linked-product region through production recovery",
      g.materials["sequenced"].state is g.materials["treated"].state, True)
    c('Bulk reagents not inherited from SOE',any(i.material=='bulk_supplies_enzyme'for i in g.steps['bulk_pcr'].inputs),True)
    assays = ('qubit', 'bioanalyzer', 'qpcr')
    c('Each QC measurement consumes its matching analytical aliquot',
      tuple(g.steps[f'measure_{key}'].inputs[0].material for key in assays),
      tuple(f'{key}_qc' for key in assays))
    c('All three analytical results end outside production',
      tuple(g.terminals[f'{key}_analysis_result'].disposition for key in assays),
      (Disposition.QC, Disposition.QC, Disposition.QC))
    c('Known phenotype barcode meaning retained',g.materials['barcode_template'].chemical_state['unpositioned_identifier'].role,'cell_barcode')
    c('Normal publication gate',g.publication_problems(),[])
    c.report()
