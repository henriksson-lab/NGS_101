"""Source-scoped original Shahi Abseq, not a BD kit or CITE-style RT recipe."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from assembly_geometry import OverlapExtension
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, complement_segments, feature, panel, protocol_graph_panels, revcomp
from pcr import PCRGeometry, PCRPrimer
import seqprimers as sp
from protocol_graph import (MolecularRelation, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    SequencingPlan, Terminal, Disposition, SourceDiscrepancy, SourceClaim, AnnotationSlot)
from protocol_views import SequencingReadout, SourceRead, assemble_page
from page import head

PAGE_FILE='abseq.html'
SOURCE='https://doi.org/10.1038/srep44447; Results Microfluidic workflow/Bioinformatic workflow; Methods'
P5_PRIMER=il.P5[:20]
P7_PRIMER=il.P7
PROBE_3TAQ1=il.INDEX2_PRIMER_RC[:23]
FILTER_HOMOLOGY='GCAGTGGTATCAACGCAGAG'
ANTIBODY_IDENTITIES={'CD3':'TTATAAC','CD19':'TTAATTG'}
UMI_NT=8
METHODS = ('Kim et al. (2022), doi:10.1007/978-1-0716-1771-7_7, PMC9122841, '
           '§§2.2, 2.4–2.5 and 3.3–3.5. Uses the 2017 native Jurkat/Raji CD3/CD19 example.')
HOMOLOGY_PRIMER = revcomp(FILTER_HOMOLOGY)
BARCODE_TEMPLATE = Construct([
    Segment('P5 priming interval', il.P5[-20:], 'p5', inferred=True),
    Segment('Fixed TATAGCCT spacer', 'TATAGCCT', inferred=True),
    Segment('TruSeq Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True),
    Segment('Cell barcode', 'N' * 10, 'cbc', placeholder=True, inferred=True,
            feature=feature('abseq.cell', 'cell_barcode', 'random')),
    Segment('Shared interval', FILTER_HOMOLOGY, inferred=True),
], 'Printed clonal-barcode template')
BARCODE_DUPLEX = Construct([
    Segment('P5 arm', il.P5, 'p5', inferred=True), *BARCODE_TEMPLATE.segments[1:],
], '100-base clonal-barcode contributor')
CD3_ORDER = Construct([
    Segment('P7 arm', P7_PRIMER, 'p7', inferred=True),
    Segment('UMI', 'N' * UMI_NT, 'umi', placeholder=True, inferred=True,
            feature=feature('abseq.umi', 'umi', 'random')),
    Segment('CD3 identity complement', revcomp(ANTIBODY_IDENTITIES['CD3']), inferred=True,
            feature=feature('abseq.antibody', 'feature_barcode', 'fixed')),
    Segment('Shared interval complement', HOMOLOGY_PRIMER, inferred=True),
], '59-base CD3 reporter order')
CD19_ORDER = Construct([
    *CD3_ORDER.segments[:2],
    Segment('CD19 identity complement', revcomp(ANTIBODY_IDENTITIES['CD19']), inferred=True,
            feature=feature('abseq.antibody', 'feature_barcode', 'fixed')),
    CD3_ORDER.segments[3],
], '59-base CD19 reporter order')
CD3_REFERENCE = Construct(complement_segments(CD3_ORDER.segments), 'CD3 copy in Read 1 orientation')
READ1 = sp.custom('Read 1', 'TruSeq Read 1 (inferred contact)', il.TRUSEQ_READ1, METHODS,
                  'The printed barcode template contains the complete TruSeq landing motif. '
                  'The study does not name the loaded sequencing primer.')


def primer_order(name, sequence):
    return Construct([Segment(name, sequence)])


def identity_components():
    sc=Scene()
    sc.strand('CD3 reporter',CD3_ORDER.segments,label='CD3 reporter oligo (author protocol order)')
    sc.strand('CD19 reporter',CD19_ORDER.segments,label='CD19 reporter oligo (author protocol order)')
    sc.note('CD19 reporter','The two orders differ only in the seven-base identity window')
    return sc

def primer_scene():
    sc=Scene()
    sc.strand('p5',[Segment('source P5 primer',P5_PRIMER)],label='P5 primer')
    sc.strand('p7',[Segment('source P7 primer',P7_PRIMER)],label='P7 primer')
    sc.strand('analytical probe',[Segment('source 3Taq1 sequence',PROBE_3TAQ1)],
              label='FAM-conjugated analytical 3Taq1 probe')
    sc.note('analytical probe', 'Pairs with 23 bases of the barcode strand’s TruSeq Read 1 '
                               'interval; the Methods do not print the FAM position.')
    return sc


def supplies(g,key,label):
    stock=g.input(key,label[0].upper()+label[1:],K.MOLECULAR)
    enzyme=g.product(key+'_enzyme','Polymerase in '+label,K.CATALYST)
    nts=g.product(key+'_nts','Nucleotides supplied in the same mix',K.MOLECULAR)
    buffer=g.product(key+'_buffer','Reaction buffer supplied in the same mix',K.CONDITION)
    g.react(key+'_inventory','Components of one supplied PCR mix; not separate additions',S.GENERIC,((stock,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
    return enzyme,nts,buffer

def soe_contributors(lysate, barcode):
    view = deepcopy(lysate)
    view.strand('cell barcode', barcode.segments, label='Independent clonal barcode strand')
    return view


def protocol_graph():
    g=ProtocolGraph('Abseq — original droplet SOE-PCR branch',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Mixed Jurkat and Raji cells (the paper does not print the mixing ratio)',K.BIOLOGICAL,primary=True)
    conjugates=g.input('conjugates','Purified antibody–DNA conjugates: 5′ thiol oligos linked with SM(PEG)6; protein/DNA complex, not pure DNA',K.MOLECULAR,chemical_state={'source_components':'CD3/CD19 antibody proteins and thiol-modified DNA reporters with SM(PEG)6 linkage; whole tag bodies/stoichiometry unassembled'})
    stained=g.product('stained','Antibody-DNA bound cells plus excess conjugates',K.MOLECULAR)
    g.react('stain','Block, Fc-block and stain cells with the antibody–DNA conjugates',S.BINDING,
        ((cells,R.TEMPLATE),(conjugates,R.STRUCTURAL),(g.input('blocking_mix','Blocking buffer: FBS, goat and mouse serum and salmon-sperm dsDNA',K.MOLECULAR),R.STRUCTURAL),(g.input('fc_block','Human BD Fc Block',K.MOLECULAR),R.STRUCTURAL),(g.input('staining_conditions','1 ml blocking buffer (2% FBS, 2% goat serum, 2% mouse serum, 1 µg/ml salmon-sperm DNA) 30 min on ice; 2.5 µg Fc Block in 100 µl, 10 min at room temperature; 1 µg of each conjugate, 30 min on ice',K.CONDITION),R.CONDITION)),(stained,))
    wash=g.input('facs_buffer','FACS buffer (PBS with FBS)',K.MOLECULAR)
    washed=g.product('washed','Washed DNA-labeled cells',K.MOLECULAR)
    unbound=g.product('unbound','Unbound conjugates in washes',K.WASTE)
    g.react('wash','Remove unbound conjugates by cell washing',S.CLEANUP,
        ((stained,R.TEMPLATE),(wash,R.STRUCTURAL),(g.input('wash_conditions','Five 1 ml washes in PBS with 2% FBS',K.CONDITION),R.CONDITION)),(washed,unbound))
    g.discard(unbound,'Removed with cell-staining washes')
    pk=g.input('proteinase','Proteinase K (NEB) in the lysis stream',K.CATALYST)
    cd3_strand = Scene()
    cd3_strand.strand('CD3 reporter', CD3_ORDER.segments,
                      label='CD3 reporter order reported with a 5′ thiol')
    released=g.product('released','Antibody DNA tags released in single-cell lysate droplets',
                       K.MOLECULAR, state=cd3_strand, inferred=True, source=METHODS)
    g.react('proteolyse','Lyse cells with proteinase K and release the antibody tags',S.DEPROTEINIZATION,
        ((washed,R.TEMPLATE),(pk,R.CATALYST),(g.input('lysis_environment','Lysis buffer 100 mM Tris pH 8.0, 2% Tween 20, 1.5 µg/µl proteinase K, co-flowed with cells in 100 µl FACS buffer with 17% Optiprep; 55 °C for 30 min',K.CONDITION),R.CONDITION),(g.input('droplet_oil','HFE 7500 oil with PEG-PFPE surfactant for the cell droplets',K.MOLECULAR),R.STRUCTURAL)),(released,))
    heat=g.input('heat','95°C for 15 min',K.CONDITION)
    inactive=g.product('inactive','Cell-lysate droplets with protease heat-inactivated',
                       K.MOLECULAR,state=released.state)
    g.react('heat_inactivate','Inactivate proteinase K before PCR',S.THERMAL_TREATMENT,
        ((released,R.TEMPLATE),(heat,R.CONDITION)),(inactive,))
    barcode_template_view = Scene()
    barcode_template_view.strand('barcode template', BARCODE_TEMPLATE.segments)
    randomer = g.input('barcode_template', 'Dilute clonal-barcode templates', K.OLIGO,
                       state=barcode_template_view, chemical_state=BARCODE_TEMPLATE, source=METHODS)
    barcode_forward = g.input('barcode_forward', 'Clonal-barcode P5 primer', K.OLIGO,
                              state=primer_order('Full P5', il.P5), source=METHODS)
    barcode_reverse = g.input('barcode_reverse', 'Clonal-barcode homology primer', K.OLIGO,
                              state=primer_order('Homology primer', HOMOLOGY_PRIMER), source=METHODS)
    barcode_polymerase,barcode_nt,barcode_buffer=supplies(g,'barcode_polymerase','the droplet PCR master mix (Platinum Multiplex PCR Master Mix with Tween 20 and PEG 6000)')
    barcode = g.product('clonal_barcode', 'Clonal barcode-containing droplet class',
                        K.MOLECULAR, state=BARCODE_DUPLEX, inferred=True)
    g.react('barcode_pcr','Amplify dilute single barcode molecules in droplets',S.PCR,
        ((randomer,R.TEMPLATE),(barcode_forward,R.STRUCTURAL),(barcode_reverse,R.STRUCTURAL),
         (barcode_polymerase,R.CATALYST),(barcode_nt,R.STRUCTURAL),(barcode_buffer,R.CONDITION)),
        (barcode,), geometry=PCRGeometry.exact(
            BARCODE_TEMPLATE, PCRPrimer('Full P5', il.P5, 20),
            PCRPrimer('Homology primer', HOMOLOGY_PRIMER, len(HOMOLOGY_PRIMER)),
            statement='The full P5 stock adds nine 5′ bases to the ordered template. '
                      'The reverse primer matches the complete shared interval.'),
        source=METHODS, relations=(MolecularRelation.PCR_PRODUCT,))
    merged_state = soe_contributors(inactive.state, barcode.state)
    pool=g.product('merged','Merged mother droplets; the productive one-lysate, one-barcode lineage is shown',
                   K.MOLECULAR, state=merged_state)
    reagent,soe_nt,soe_buffer=supplies(g,'soe_reagents','the Platinum Multiplex PCR Master Mix of the merged PCR droplet')
    tween=g.input('soe_tween','Tween 20 additive of the droplet PCR master mix',K.MOLECULAR)
    peg=g.input('soe_peg','PEG 6000 additive of the droplet PCR master mix',K.MOLECULAR)
    p5=g.input('p5','Source-written P5 primer for SOE-PCR droplets',K.OLIGO,
               state=Construct([Segment('P5',P5_PRIMER)]))
    p7=g.input('p7','Source-written P7 primer for SOE-PCR droplets',K.OLIGO,
               state=Construct([Segment('P7',P7_PRIMER)]))
    g.react('droplet_merge','Electrocoalesce one lysate and one clonal barcode droplet with PCR reagents',S.POOL,
        ((inactive,R.TEMPLATE),(barcode,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),
         (reagent,R.CATALYST),(soe_nt,R.STRUCTURAL),(soe_buffer,R.CONDITION),
         (tween,R.STRUCTURAL),(peg,R.STRUCTURAL),
         (g.input('soe_mix_levels','2% (w/v) Tween 20, 2% (w/v) PEG 6000 and 200 nM each primer in the PCR droplet mix',K.CONDITION),R.CONDITION)),(pool,),changes_molecule=False)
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
        antibody_copy = g.product(f'soe_antibody_{i}', f'CD3 tag contributor in daughter {i}',
                                  K.MOLECULAR, state=cd3_strand, chemical_state=CD3_REFERENCE,
                                  inferred=True)
        barcode_copy = g.product(f'soe_barcode_{i}', f'Cell-barcode contributor in daughter {i}',
                                 K.MOLECULAR, state=BARCODE_DUPLEX, inferred=True)
        g.react(f'soe_{i}', f'Begin SOE-PCR within daughter {i}', S.PCR,
                ((daughter,R.TEMPLATE),(daughter_p5,R.STRUCTURAL),(daughter_p7,R.STRUCTURAL),
                 (daughter_enzyme,R.CATALYST),(daughter_nt,R.STRUCTURAL),(cycling,R.CONDITION)),
                (antibody_copy, barcode_copy, residual_enzyme), source=exchange_source,
                geometry=PCRGeometry.unavailable(
                    daughter.state, reason='The starting mixture contains separate contributors. '
                    'The two exterior primers face each other after overlap extension.'))
        overlap = OverlapExtension(barcode_copy.id, antibody_copy.id, BARCODE_DUPLEX, CD3_REFERENCE,
                                   len(FILTER_HOMOLOGY),
                                   'The ordered barcode and CD3 strands pair across the 20-base 3′ '
                                   'homology. The observed contributor sizes predict a 139-bp product.')
        paired = g.product(f'overlap_pair_{i}', f'Annealed pair in daughter {i}', K.MOLECULAR,
                           state=overlap, inferred=True, source=METHODS)
        anneal = f'anneal_soe_{i}'
        g.react(anneal, 'Pair the two 3′ homology arms', S.HYBRIDIZATION,
                ((antibody_copy,R.TEMPLATE), (barcode_copy,R.STRUCTURAL)),
                (paired,), source=METHODS)
        linked_ref = overlap.product('Predicted 139-base Abseq CD3 library strand')
        linked = g.product(f'linked_{i}', f'Linked SOE products in daughter {i}', K.MOLECULAR,
                           state=Scene.duplex(linked_ref.segments, label=f'Daughter {i}: linked CD3 duplex'),
                           chemical_state=linked_ref, inferred=True)
        g.react(f'extend_soe_{i}', f'Extend the paired 3′ ends in daughter {i}',
                S.EXTENSION, ((paired,R.TEMPLATE),(residual_enzyme,R.CATALYST)),
                (linked,), geometry=overlap, source=METHODS,
                relations=(MolecularRelation.OVERLAP_EXTENSION,))
        g.declare_overlap_product(linked)
        g.declare_reviewed_scope((f'soe_{i}', anneal, paired.id, f'extend_soe_{i}', linked.id), METHODS)
        linked_daughters.append(linked)
    breaker = g.input('emulsion_breaker', 'Perfluorooctanol and centrifugation', K.CONDITION)
    combined = Scene()
    for i, daughter in enumerate(linked_daughters, 1):
        top = daughter.state.strands["top"]
        bottom = daughter.state.strands["bottom"]
        strand = f"daughter {i} top"
        combined.strand(strand, top.segs, label=top.label)
        combined.anneal(f"daughter {i} bottom", bottom.segs, to=strand,
                        pair=("left: Shared interval'", "left: Shared interval"), label=bottom.label)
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
    treated=g.product('treated','Linked DNA after unlinked ssDNA tag digestion',K.MOLECULAR, state=recovered.state, chemical_state=linked_daughters[0].chemical_state)
    g.react('exo_digest','Digest remaining unlinked ssDNA antibody tags',S.DIGESTION,
        ((recovered,R.TEMPLATE),(exo,R.CATALYST)),(treated,))
    bulk_pol,bulk_nt,bulk_buf=supplies(g,'bulk_supplies','the bulk-PCR mix (the author protocol reuses the SOE primers and cycling but does not name this mix)')
    bulk_f = g.input('bulk_forward', 'P5-short for bulk PCR', K.OLIGO,
                     state=primer_order('P5-short', P5_PRIMER), source=METHODS)
    bulk_r = g.input('bulk_reverse', 'P7 for bulk PCR', K.OLIGO,
                     state=primer_order('P7', P7_PRIMER), source=METHODS)
    library = g.product('library', 'Bulk-amplified Abseq stock', K.LIBRARY,
                        state=treated.chemical_state, inferred=True)
    g.react('bulk_pcr','Amplify the recovered duplex with the same P5-short and P7 ends',S.PCR,
        ((treated,R.TEMPLATE),(bulk_f,R.STRUCTURAL),(bulk_r,R.STRUCTURAL),
         (bulk_pol,R.CATALYST),(bulk_nt,R.STRUCTURAL),(bulk_buf,R.CONDITION)), (library,),
        source=METHODS, geometry=PCRGeometry.exact(
            treated.chemical_state, PCRPrimer('P5-short', P5_PRIMER, len(P5_PRIMER)),
            PCRPrimer('P7', P7_PRIMER, len(P7_PRIMER)),
            statement='P5-short reuses the first 20 bases of the full P5 arm. '
                      'Copying continues across the existing P5 suffix. The P7 order binds '
                      'at the other end.'), relations=(MolecularRelation.PCR_PRODUCT,))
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
    load=g.product('sequenced','MiSeq loading portion',K.LIBRARY,
                   state=stock.state,inferred=True)
    rest=g.product('library_stock','Library stock left after loading (amount not reported)',K.LIBRARY,
                   state=stock.state,inferred=True)
    g.react('load_allocate','Take the sequencing portion',S.SPLIT,((stock,R.TEMPLATE),),(load,rest));g.mark_terminal(Terminal(rest.id,Disposition.STORED,'Remaining stock; not sequenced in the report'))
    g.sequence(load, SequencingPlan(library=library.state, primers=(READ1,),
        acquired_roles=('Read 1',), read_lengths={'Read 1':50}, read_uses={'Read 1':'extract'},
        limitation='The 2017 paper reports a 50-cycle MiSeq v2 single read. The 2022 author '
                   'protocol describes 45 cycles and assigns the reused bulk primers. The '
                   'TruSeq Read 1 contact is inferred and the eight-base TATAGCCT spacer has '
                   'no independently acquired index read in the 2017 report.'))
    g.declare_reviewed_scope(('cells','conjugates','stain','stained','facs_buffer','washed','unbound','wash',
        'proteinase','released','proteolyse','heat','inactive','heat_inactivate',
        'barcode_polymerase','clonal_barcode','merged','soe_reagents',
        'droplet_merge','p5','p7','emulsion_breaker','break_emulsion','column','recovered','column_waste','recover','exo',
        'treated','exo_digest','library'),SOURCE)
    g.annotate(SourceDiscrepancy(target='barcode_template',title='Cell-barcode width differs within the article',
        claims=(SourceClaim('Published Results, barcode-emulsion generation and bioinformatics','Random 10-mers; cell barcodes described as 10 bp.'),
                SourceClaim('Published Methods, Bioinformatics','Cell Barcodes printed as NNNN NNNN (eight N characters).'),
                SourceClaim('Original archived Figure 5f, example cell barcodes',
                            'The plotted example cell-barcode labels each have ten bases.')),
        model_choice='The 10-base random window follows the Results, Figure 5f and the 2022 author protocol.',
        evidence='The original Figure 5f image confirms ten-base example labels, while the Methods notation remains eight N characters.',
        uncertainty='The article does not say whether the eight-N Methods notation abbreviates the ten-base window or describes a different barcode construct.',
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    g.declare_reviewed_scope(('blocking_mix', 'fc_block', 'staining_conditions', 'wash_conditions', 'soe_mix_levels', 'lysis_environment', 'droplet_oil', 'barcode_polymerase_inventory', 'soe_reagents_inventory', 'soe_tween', 'soe_peg', 'split_four', 'bulk_supplies', 'bulk_supplies_inventory', 'final_qc_allocate', 'load_allocate', 'sequenced'),'Same publishedPMC5349531 Methods132/140/144 and Results68–82: source molecular carriers/PCR supply classes/four actual pre-PCR daughter portions/analytical and15pM loading allocations. Array inventory views are not fresh duplicate doses; bulk formulation unassembled.')
    g.declare_reviewed_scope(('barcode_template','barcode_forward','barcode_reverse','barcode_pcr',
                              'bulk_forward','bulk_reverse','bulk_pcr'), METHODS)
    return g.require_publishable()

def render_page():
    g = protocol_graph()
    plan = g.sequencing['sequenced']
    readout = SequencingReadout(
        'sequenced',
        caption='INFERRED — CD3 library and candidate TruSeq Read 1 contact',
        note='The MiSeq single-read run counts antibody tags per cell. The shared interval '
             'is the sequence used to filter reads. The ten-base cell barcode in the drawing '
             'follows the Results and Figure 5f. The Methods show eight N characters.',
        reads=(SourceRead('Read 1', plan.read_lengths['Read 1'],
                          'Cell barcode, antibody identity and UMI. Filter by the shared '
                          'sequence and count unique antibody-tag UMIs per cell. The inferred contact '
                          'places these fields in cycles 1–45, with five downstream cycles.', 'extract'),),
    ).render(g)
    return assemble_page(g,(head('Abseq — original droplet protein reporters'),
        '<main class="wrap" data-protocol-complete="true"><h1>Abseq</h1>'
        '<p>DNA-tagged antibodies report cell-surface proteins. Droplet SOE-PCR links each '
        'reporter to the clonal barcode of its cell.</p>'
        '<p><a href="https://doi.org/10.1038/srep44447">Shahi et al. (2017)</a> · '
        '<a href="01_abseq.html">Research note</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<h2>From the droplet to the sequenced reporter</h2>',
        '<p>Overlap-extension PCR in one daughter droplet links the cell barcode to '
        'that cell’s antibody tags. After the daughter fractions are combined, Exonuclease I '
        'removes unlinked single-stranded tags. Bulk PCR amplifies the retained reporter '
        'for the single-end run.</p>',
        protocol_graph_panels(g, cls='long', collapse_precursors=True,
                              first_view=(('linked_1', 'cycled_input_1'),
                                          ('treated', 'recovered'),
                                          ('library', 'treated'))),
        readout,
        '<details><summary>Cell-barcode width evidence</summary>',
        AnnotationSlot.BEFORE_WORKFLOW,
        '</details>',
        '<details><summary>Preparation conditions and reference components</summary>',
        '<h2>Preparation</h2><ol><li>Block and stain Jurkat/Raji cells with purified antibody–DNA complexes, then wash away unbound material.</li><li>Lyse in proteinase-K droplets, heat-inactivate the protease and separately prepare a dilute clonal-barcode emulsion.</li><li>Merge lysate, barcode and reagent droplets; mix and split each mother droplet into four actual portions before 11 cycles of SOE-PCR.</li><li>Break the emulsion, recover DNA, digest unlinked ssDNA with ExoI and carry out source-positive bulk PCR with the P5-short and P7 primers identified in the later author protocol.</li><li>Allocate Qubit/Bioanalyzer/qPCR material and sequence a 15 pM library contribution on MiSeq v2: single-read 50 cycles.</li></ol>',
        '<h2>Known components</h2>',panel(identity_components().rows(),caption='CD3 and CD19 reporter oligos as printed in the author protocol: P7 arm, eight-base UMI, antibody identity and the shared 3′ homology'),panel(primer_scene().rows(),caption='Printed P5 and P7 primers for SOE analysis (20 and 24 bases). The author protocol identifies this same pair for bulk amplification.'),
        '<p>The SOE analysis Methods print the FAM 3Taq1 probe separately from the sequence '
        'used to filter the reads. Published discrepancy: the Methods say the probe targets the '
        'shared homology domain, but its printed sequence pairs with the TruSeq Read 1 interval '
        'of the barcode strand. The page keeps the printed sequence. The inferred overlap register comes from the ordered contributor strands.</p>',
        '</details></main>'))

def selftest():
    from checks import Check
    from presentation_audit import Presentation, sequencing_end_problems
    c=Check();g=protocol_graph()
    c('No reverse transcription substituted for DNA SOE-PCR',any(x.kind is S.REVERSE_TRANSCRIPTION for x in g.steps.values()),False)
    c('Proteinase is inactivated upstream of droplet merger',g.steps['droplet_merge'].inputs[0].material,'inactive')
    c('The barcode template carries the reported ten-base random window',
      [(seg.top, seg.placeholder) for seg in BARCODE_TEMPLATE if seg.name == 'Cell barcode'],
      [('N' * 10, True)])
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name/'srep44447_PMC5349531.xml.txt'
    if source.exists():
        text=''.join(source.read_text().split())
        for seq in (P5_PRIMER,P7_PRIMER,PROBE_3TAQ1,FILTER_HOMOLOGY):c('Source transcription '+seq,seq in text)
    else:c.skip('Source transcription','External article unavailable')
    chapter = source.with_name('kim-2022-abseq_PMC9122841.1.xml.txt')
    if chapter.exists():
        text = chapter.read_text()
        orders = ''.join(text.split())
        c('The complete CD3, CD19 and clonal barcode orders match the author chapter',
          [f'5′-{order.top()}-3′' in orders for order in (CD3_ORDER, CD19_ORDER, BARCODE_TEMPLATE)],
          [True, True, True])
        c('The author chapter specifies reuse of the droplet primers in bulk PCR',
          'Perform a second round of bulk PCR using the same primers' in text, True)
    else:
        c.skip('Author chapter transcription', 'External author manuscript unavailable')
    c('Conjugates are protein/DNA complexes',g.materials['conjugates'].kind,K.MOLECULAR)
    molecular_outputs = [key for key in g.steps['split_four'].outputs if g.materials[key].state]
    c('Four molecular daughter portions exist before PCR', molecular_outputs,
      [f'daughter_{i}' for i in range(1,5)])
    for i in range(1, 5):
        c(f'SOE uses daughter {i} after the oil exchange',
          g.steps[f'soe_{i}'].inputs[0].material, f'cycled_input_{i}')
        c(f'Overlap uses polymerase carried from PCR in daughter {i}',
          g.producer_of(g.steps[f'extend_soe_{i}'].inputs[1].material).id, f'soe_{i}')
        anneal = g.producer_of(g.steps[f'extend_soe_{i}'].inputs[0].material)
        c(f'Overlap stays in daughter {i}', tuple(port.material for port in anneal.inputs),
          (f'soe_antibody_{i}', f'soe_barcode_{i}'))
    c('Aqueous fractions meet at emulsion break',
      tuple(port.material for port in g.steps['break_emulsion'].inputs if port.role is R.TEMPLATE),
      tuple(f'linked_{i}' for i in range(1, 5)))
    c("The loading state comes from the bulk-PCR product",
      g.materials["sequenced"].state is g.materials["library"].state, True)
    library = g.materials['sequenced'].state
    c('The documented contributor widths predict the reported 139-base product',
      (len(BARCODE_DUPLEX), len(CD3_ORDER), len(library)), (100, 59, 139))
    c('The two reported bulk primers retain the full P5 and P7 ends',
      (library.segments[0].top, library.segments[-1].top), (il.P5, revcomp(P7_PRIMER)))
    c('The retained library carries the filter motif and CD3 in the same orientation',
      FILTER_HOMOLOGY + ANTIBODY_IDENTITIES['CD3'] in library.top(), True)
    c('The inferred TruSeq contact is present in the retained library',
      sp.verify(library, (READ1,), ('Read 1',)), [])
    plan = g.sequencing['sequenced']
    c('The study run remains single-read and 50 cycles',
      (plan.acquired_roles, plan.read_lengths), (('Read 1',), {'Read 1': 50}))
    c('Bulk reagents not inherited from SOE',any(i.material=='bulk_supplies_enzyme'for i in g.steps['bulk_pcr'].inputs),True)
    assays = ('qubit', 'bioanalyzer', 'qpcr')
    c('Each QC measurement consumes its matching analytical aliquot',
      tuple(g.steps[f'measure_{key}'].inputs[0].material for key in assays),
      tuple(f'{key}_qc' for key in assays))
    c('All three analytical results end outside production',
      tuple(g.terminals[f'{key}_analysis_result'].disposition for key in assays),
      (Disposition.QC, Disposition.QC, Disposition.QC))
    c('Known barcode roles survive the two PCRs and overlap extension',
      [seg.feature.role for seg in library if seg.feature],
      ['cell_barcode', 'feature_barcode', 'umi'])
    c('Normal publication gate',g.publication_problems(),[])
    page = render_page()
    presentation = Presentation()
    presentation.feed(page)
    presentation.close()
    c('The visible production route reaches the sequencing library',
      [diagram['sequencing_endpoint'] for _, diagram in presentation.open_workflows()], ['true'])
    c('Open readout ends match the visible production route', sequencing_end_problems(page), [])
    c.report()
