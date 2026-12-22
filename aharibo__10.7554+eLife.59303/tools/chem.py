"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, complement_segments, feature, panel, workflow_from_protocol_graph, workflow_panel
from illumina import P5, P7_RC
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
from protocol_views import render_annotations
from protocol_model import role

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,product_kind=K.MOLECULAR):
    molecular=kind==S.GENERIC or key=='rnase_stop'
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else (K.MOLECULAR if molecular else K.CONDITION))
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',product_kind,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular else R.CONDITION))]
    if key=='rnase_stop':
        env=g.input(key+'_environment','Source 10min on ice',K.CONDITION);inputs.append((env,R.CONDITION))
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.GENERIC:kwargs['changes_molecule']=False
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def allocate_library_qc(g, library):
    sizing = g.product('library_qc_size', 'DNA 1000 Bioanalyzer size-check aliquot', K.QC)
    quantification = g.product('library_qc_quantity', 'Qubit dsDNA HS quantification aliquot', K.QC)
    retained = g.product('library_qc_retained', 'Retained production DNA library',
                         K.LIBRARY,state=library.state)
    g.react('library_qc', 'Allocate material to the separate sizing and quantification assays',
            S.SPLIT, ((library,R.TEMPLATE),), (retained,sizing,quantification),
            changes_molecule=False)
    source = 'Published eLife v2 PMC7932693 JATS line 408, RNA-seq library preparation.'
    for key, aliquot, assay_label, result_label in (
        ('size', sizing, 'Agilent 2100 Bioanalyzer DNA 1000 Kit #5067-1504',
         'Library fragment-size distribution'),
        ('quantity', quantification, 'Qubit dsDNA HS Assay Kit #Q32851',
         'Library concentration'),
    ):
        assay = g.input('library_' + key + '_assay', assay_label, K.CONDITION, source=source)
        result = g.product('library_' + key + '_result', result_label, K.QC)
        g.react('measure_library_' + key, 'Measure ' + result_label.lower(),
                S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (result,),
                changes_molecule=False, source=source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Independent analytical material.'))
        g.declare_reviewed_scope((assay.id, 'measure_library_' + key), source)
    g.declare_reviewed_scope(('library_qc',), source)
    return retained

from dataclasses import replace
def supplies(g,key,label,items):
    stock=g.input(key+'_supplies',label+'; physical source inventory, stock packaging/count unassembled',K.MOLECULAR)
    components=[g.product(key+'_'+name,text,kind) for name,text,kind in items]
    g.react(key+'_inventory','Bookkeeping of actual source supplies; no extra fresh doses or premix factory asserted',S.GENERIC,((stock,R.STRUCTURAL),),components,changes_molecule=False)
    return components

SOURCE='Published eLife59303v2 mainMethods335–365/405–407/453–465; primarypublisherXML/PDFidentity2021VOR checked. DOI10.7554/eLife.59303. Appendedreviewhistorynotoperativerecipe.'
RNA_ARCHIVE = 'SRA SRX9865045 / SRR13452134 in PRJNA692822, library AHARIBO_mESC_2'
@dataclass(frozen=True)
class NascentComplex:
    rna_id:str
    peptide_id:str
    azide_sites:tuple
    clicked_sites:tuple=()
    def __post_init__(self):
        if not self.rna_id or not self.peptide_id or len(set(self.azide_sites))!=len(self.azide_sites) or len(set(self.clicked_sites))!=len(self.clicked_sites) or set(self.azide_sites)&set(self.clicked_sites):raise ValueError('ExplicitindependentRNA/peptideidentities anddistinctreactivesitesrequired')
        if not all(isinstance(x,str) and x for x in self.azide_sites+self.clicked_sites):raise ValueError('Named source-selectedAHApeptidesitesrequired')
    def click_selected(self,sites):
        if not sites or len(set(sites))!=len(sites) or not set(sites)<=set(self.azide_sites):raise ValueError('CallerselectedunconsumedpeptideAHAazidesrequired')
        return replace(self,azide_sites=tuple(x for x in self.azide_sites if x not in sites),clicked_sites=self.clicked_sites+tuple(sites))
    @property
    def rna_biotin_sites(self):return ()
    def proteolyze_selected(self):return {'rna_id':self.rna_id,'peptide_remnants_with_biotin':self.clicked_sites,'other_protein_products':'unassembled','rna_direct_biotin':()}

def graph_for_scope(footprints=False,aha_present=True):
    if type(footprints)is not bool or type(aha_present)is not bool:raise ValueError('Explicitsourcepreparation/controlchoice required')
    g=ProtocolGraph('AHARIBO — '+('RPF' if footprints else 'RNAseq'),authority=SOURCE,representation='published_instance')
    sample = ('Selected mouse embryonic stem-cell AHARIBO RNA sample'
              if not footprints and aha_present else
              'Source ribosome-footprint preparation or AHA-minus analytical comparison')
    x=g.input('cells',sample,K.MOLECULAR,primary=True)
    x=op(g,'methionine_deplete',x,'Source40minmethionine-depletionmedium',S.GENERIC,reagent='Sourcemethionine-freeculturemedium/leucine aslocallyspecified')
    if aha_present:
        aha=g.input('aha','Source250uML-azidohomoalanine, incorporatedintonascentprotein ratherthanRNA',K.MOLECULAR);medium=g.input('pulse_conditions','Source30minAHA pulse/cultureconditions',K.CONDITION);p=g.product('labeled_cells','NascentproteinAHA-containingcellpopulation plusunlabeledproteins/RNA andcompanions; incorporation/yield/siteoccupancynotpredicted',K.MOLECULAR)
        g.react('aha_pulse','SourceAHAmetabolicpulse',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(aha,R.STRUCTURAL),(medium,R.CONDITION)),(p,));x=p
    else:x=op(g,'no_aha',x,'SourceAHAminuscontrol; nocovalentAHAincorporationasserted',S.GENERIC,reagent='Sourcecontrolmedium')
    if footprints:
        x=op(g,'rpf_preparation',x,'SourceRPFMethods453CYHpretreatment, rapidiceharvest andRL001-1lysis; relationtocommonsBlocktimingnotunified',reagent='SourceRPFlysisRL001-1/CYH; exactschedulingrelativecommonmetabolicpulseunassembled',product='SourceRPFcelllysate beforeclarifiedinput; exactkitlysischemistryunreviewed, no commonRNAseqwash/DNaseI/proteaseinhibitorrecipeimposed')
        x=clean(g,'rpf_clarify',x,'SourceRPFclarifiedlysaterecovery; exactclarificationparametersunreviewed')
    else:
        x=op(g,'sblock',x,'Sourceanisomycin-containingproprietarysBlock10min thenice',S.GENERIC,
             reagent='Study sBlock stock; historical formulation unassigned')
        x=clean(g,'cell_wash',x,'SourcecoldPBS/sBlockwash; recovercellpreparation')
        salts,detergents,sblock,dnase,ribolock,inhibitors= supplies(g,'lysis','Actual source hypotonic lysis supplies',[
            ('buffer','Source 0.01M NaCl/0.01M MgCl2/0.01M Tris-HCl',K.CONDITION),
            ('detergents','Source 1% Triton-X100 and 1% sodium deoxycholate',K.MOLECULAR),
            ('sblock','Source 1x proprietary anisomycin-containing sBlock',K.MOLECULAR),
            ('dnase','Source 5U/ml DNase I',K.CATALYST),
            ('ribolock','Source 200U/ml RiboLock RNase inhibitor',K.MOLECULAR),
            ('inhibitors','Source 1x protease inhibitor cocktail',K.MOLECULAR)])
        lysed=g.product('lyse_product','Hypotonic lysate with source enzyme/inhibitor/detergent companions',K.MOLECULAR)
        g.react('lyse','Source hypotonic cell lysis with actual molecular contributors',S.EXTRACTION,((x,R.TEMPLATE),(salts,R.CONDITION),(detergents,R.STRUCTURAL),(sblock,R.STRUCTURAL),(dnase,R.CATALYST),(ribolock,R.STRUCTURAL),(inhibitors,R.STRUCTURAL)),(lysed,))
        x=lysed
        x=clean(g,'clarify',x,'Sourceclarifiedlysaterecovery; RNAseqmain18000g4C5min removesnuclei/debris')
        preparation = [
            'cells', 'methionine_deplete_reagent', 'methionine_deplete', 'sblock_reagent',
            'sblock', 'cell_wash_condition', 'cell_wash', 'lysis_supplies', 'lysis_inventory',
            'lyse', 'clarify_condition', 'clarify',
        ]
        if aha_present:
            preparation.extend(('aha', 'pulse_conditions', 'aha_pulse'))
        g.declare_reviewed_scope(preparation,
                                 'Published eLife v2 Method lines 335–351, selected RNA-seq cell preparation')
    if footprints:
        x=op(g,'rnase',x,'SourceRNaseI1.3U45minRT withsBlock',S.DIGESTION,reagent='SourceRNaseIAM2295/WbufferRL001-4',product='RPF-containinglysateplusdigestedRNAproducts/ribosomes/peptides; nopurefootprintclassasserted')
        x=op(g,'rnase_stop',x,'SourceSuperaseIn10minonice',S.QUENCHING,reagent='SourceRNaseinhibitorAM2696')
    ligand=g.input('dbco_biotin','Source50uMdibenzocyclooctyne-PEG4-biotin760749; solubleRNA/RPFcaptureligand,notMag-DBCObeadsubstitution',K.MOLECULAR);conditions=g.input('click_conditions','SourceWbuffer100ul/SuperaseIn,1h4C9rpm',K.CONDITION);clicked=g.product('clicked_mix','Sourcepeptideazide/DBCOcoupledclasses carrybiotin; RNAassociationremainsnoncovalent. Otherligandreactivity/background/freeDBCO/reactionmaterialretained',K.MOLECULAR)
    inhibitor=g.input('click_rnase_inhibitor','Source 40 U Superase-In in RNAseq capture reaction; RPF inhibitor amount unassigned' if not footprints else 'Source Superase-In inhibitor contribution carried from RNase stop; no new 40 U dose asserted',K.MOLECULAR) if not footprints else None
    click_inputs=[(x,R.TEMPLATE),(ligand,R.STRUCTURAL),(conditions,R.CONDITION)]
    if inhibitor is not None:click_inputs.append((inhibitor,R.STRUCTURAL))
    g.react('click','Source solubleDBCO-biotin coupling beforemagneticcapture',S.CHEMICAL_CONVERSION,click_inputs,(clicked,))
    beads=g.input('capture_beads','Source50uleMagSi-cN018-eMS-001',K.SELECTION);bound=g.product('bound','Bead-associatedbiotinpeptide/ribosome/RNAcomplexpopulation, backgroundnotzero',K.MOLECULAR);flow=g.product('capture_flow','Actualmagnetseparatedsourceflowthrough',K.WASTE)
    g.react('capture','Source30min4Ccapture thenmagnetonice',S.AFFINITY_CAPTURE,((clicked,R.TEMPLATE),(beads,R.SELECTION)),(bound,flow));g.discard(flow,'Sourcesupernatantsdiscarded; noidealchemicalpartitionassumed.')
    wash_label = '500 µL PBS with Triton X-100, sBlock and RiboLock'
    first_wash = clean(g, 'wash_first', bound, 'First magnetic wash with ' + wash_label)
    washed = clean(g, 'wash_second', first_wash, 'Second magnetic wash with fresh ' + wash_label)
    w_buffer = g.input('capture_resuspension_buffer', '200 µL W-buffer', K.CONDITION)
    x = g.product('resuspended_capture', 'Washed bead-associated complexes transferred in W-buffer',
                  K.MOLECULAR, state=washed.state)
    g.react('resuspend_capture', 'Resuspend washed beads and transfer to a new vial',
            S.GENERIC, ((washed, R.TEMPLATE), (w_buffer, R.CONDITION)), (x,),
            changes_molecule=False)
    sds,pk= supplies(g,'proteolysis','Actual source proteolysis additions',[
        ('sds','Source 20 ul 10% SDS added to 200 ul W-buffer suspension',K.MOLECULAR),
        ('pk','Source 5 ul Proteinase K Qiagen19131',K.CATALYST)])
    proteolysis_env=g.input('proteolysis_conditions','Source 37C 75min',K.CONDITION)
    digested=g.product('proteolyze_product','RNA and proteolysis/peptide-biotin remnants, beads and reagents retained until phase separation; no biotin transfer to RNA',K.MOLECULAR)
    g.react('proteolyze','Source SDS/Proteinase K treatment before phenol extraction',S.DEPROTEINIZATION,((x,R.TEMPLATE),(sds,R.STRUCTURAL),(pk,R.CATALYST),(proteolysis_env,R.CONDITION)),(digested,))
    x=digested
    phenol=g.input('phenol_reagents','Source equal volume acid phenol/chloroform/isoamyl alcohol pH4.5',K.MOLECULAR)
    mixed=g.product('phenol_mixture','Actual phase-extraction mixture before centrifugation/aqueous transfer',K.MOLECULAR)
    g.react('phenol_mix','Add actual organic extraction reagents before phase separation',S.GENERIC,((x,R.TEMPLATE),(phenol,R.STRUCTURAL)),(mixed,),changes_molecule=False)
    x=mixed
    x=clean(g,'phenol',x,'Sourceacidphenol:chloroform:isoamylalcoholpH4.5,14000g5min aqueousphasetransfer')
    precip=g.input('precipitation_reagents','Source 500 ul isopropanol and 2 ul GlycoBlue',K.MOLECULAR)
    precipitated=g.product('precipitate_product','Precipitated RNA plus solvent/carrier companions before centrifugation',K.MOLECULAR)
    env=g.input('precipitation_conditions','Source 3min room temperature then -80C overnight',K.CONDITION)
    g.react('precipitate','Source isopropanol/GlycoBlue precipitation',S.GENERIC,((x,R.TEMPLATE),(precip,R.STRUCTURAL),(env,R.CONDITION)),(precipitated,),changes_molecule=False)
    precipitated=clean(g,'precipitation_spin',precipitated,'Source 14000g 30min; remove supernatant before ethanol wash')
    ethanol=g.input('ethanol_wash','Source 500 ul 70% ethanol pellet wash',K.MOLECULAR)
    wash_mix=g.product('ethanol_wash_mixture','Actual precipitation/wash material before final recovered pellet',K.MOLECULAR)
    g.react('ethanol_add','Source ethanol wash inventory; physical centrifugation boundary follows',S.GENERIC,((precipitated,R.TEMPLATE),(ethanol,R.STRUCTURAL)),(wash_mix,),changes_molecule=False)
    x=wash_mix
    recovered_rna = Scene()
    recovered_rna.strand('recovered RNA', [
        Segment('Selected recovered RNA interval', 'N' * 24, placeholder=True,
                note='Sequence unknown. The drawn width does not specify native RNA length.')
    ])
    pellet = clean(g, 'pellet', x, 'Centrifuge the wash and air-dry the retained RNA pellet',
                   state=recovered_rna)
    recovery_source = 'Published eLife v2 RNA extractions, PMC7932693 JATS 360 and 466'
    water = g.input('pellet_water', '10 µL nuclease-free water', K.CONDITION, source=recovery_source)
    x = g.product('resuspended_rna', 'Recovered RNA resuspended in water', K.MOLECULAR,
                  state=pellet.state)
    g.react('resuspend_pellet', 'Resuspend the dried RNA pellet in water', S.GENERIC,
            ((pellet, R.TEMPLATE), (water, R.CONDITION)), (x,),
            changes_molecule=False, source=recovery_source)
    g.declare_reviewed_scope((water.id, 'resuspend_pellet'), recovery_source)
    if not footprints:
        g.declare_reviewed_scope(
            ('dbco_biotin', 'click_conditions', 'click_rnase_inhibitor', 'click',
             'capture_beads', 'capture', 'wash_first_condition', 'wash_first',
             'wash_second_condition', 'wash_second', 'capture_resuspension_buffer',
             'resuspend_capture', 'proteolysis_supplies', 'proteolysis_inventory',
             'proteolysis_conditions', 'proteolyze', 'phenol_reagents', 'phenol_mix',
             'phenol_condition', 'phenol', 'precipitation_reagents', 'precipitation_conditions',
             'precipitate', 'precipitation_spin_condition', 'precipitation_spin',
             'ethanol_wash', 'ethanol_add', 'pellet_condition', 'pellet'),
            'Published eLife v2 Method lines 357–359, capture and RNA recovery for RNA-seq',
        )
    if footprints:
        footprints_view = scene('selected RNA footprints', '[25–35 nt RNA footprints]')
        x = clean(g, 'rpf_size', x,
                  'Recover the 25–35 nt RNA fraction from the denaturing TBE–urea gel',
                  state=footprints_view)
        x=op(g,'library',x,'Prepare the footprint library with RiboLace module 2',
             reagent='Historical RiboLace RL001_mod2 supplies',
             product='Footprint DNA library with ordered ends and primers unassigned',
             state=scene('footprint DNA library', '[RiboLace library ends and insert unresolved]'),
             product_kind=K.LIBRARY)
        footprint_source = 'Published eLife v2 AHARIBO Ribo-seq Methods, line 465'
        instrument = g.input('footprint_hiseq', 'Illumina HiSeq 2500 for the footprint library',
                             K.CONDITION, source=footprint_source)
        submitted = g.product('footprint_submission', 'Footprint library at single-end acquisition',
                              K.LIBRARY, state=x.state)
        g.react('submit_footprint_library', 'Send the purified footprint library to the HiSeq',
                S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
                changes_molecule=False, source=footprint_source)
        g.declare_reviewed_scope((instrument.id, 'submit_footprint_library', submitted.id),
                                 footprint_source)
        x = submitted
        acquisition = ('Source HiSeq 2500 single-end 50 bases. Footprint processing removes the '
                       '5′ adapter, discards reads shorter than 20 bases, then trims the first '
                       'base of the remaining reads. Historical module 2 primer and index '
                       'geometry remain open. The independent mESC footprint replicate 2 '
                       'archive SRR13800643 stores one fixed 51-base populated field on HiSeq '
                       '2500 and one empty field.')
    else:
        rna_qc_source = 'Published eLife v2 Methods, AHARIBO-rC RNA isolation, JATS line 359'
        for key, label in (
                ('rna_sizing', '2100 Bioanalyzer with RNA 6000 Nano Reagents'),
                ('rna_quantitation', 'Qubit RNA HS Assay Kit')):
            aliquot = g.product(key+'_aliquot', 'Analytical RNA aliquot if QC is performed',
                                K.QC, inferred=True)
            retained = g.product(key+'_retained', 'RNA stock retained for library selection',
                                 K.MOLECULAR, state=x.state, inferred=True)
            g.react(key+'_allocate', 'INFERRED — allocate RNA for optional input QC',
                    S.SPLIT, ((x,R.TEMPLATE),), (retained,aliquot), changes_molecule=False,
                    source=rna_qc_source)
            method = g.input(key+'_method', label, K.CONDITION,
                             source=rna_qc_source, inferred=True)
            result = g.product(key+'_result', 'Analytical RNA result', K.QC, inferred=True)
            g.react(key+'_measure', 'INFERRED — measure the optional RNA aliquot',
                    S.GENERIC, ((aliquot,R.TEMPLATE),(method,R.CONDITION)), (result,),
                    changes_molecule=False, source=rna_qc_source)
            g.mark_terminal(Terminal(result.id, Disposition.QC, 'Optional analytical material.'))
            g.declare_reviewed_scope((key+'_allocate', method.id, key+'_measure'), rna_qc_source)
            x = retained
        selected=g.product('library_rna_5ng','Actual 5 ng RNA selected from recovered RNA stock',
                           K.MOLECULAR,state=x.state)
        stock=g.product('rna_stock_remainder','Untransferred recovered RNA stock if any; amount and later fate unassembled',
                        K.MOLECULAR,state=x.state)
        g.react('library_allocate','Source 10 ul RNA recovery then 5 ng library-input allocation; no invented concentration',S.SPLIT,((x,R.TEMPLATE),),(selected,stock))
        g.declare_reviewed_scope(('library_allocate',),
                                 'Published eLife v2 Method lines 359 and 407, extraction and library input')
        g.mark_terminal(Terminal(stock.id,Disposition.UNRESOLVED,'Untransferred stock amount/fate unresolved; optional RNA assays not asserted universal.'))
        x=selected
        x = stranded_library(g, x)
        x=allocate_library_qc(g,x)
        sequencing_source = 'Published eLife v2 Methods, RNA sequencing and data analysis'
        core = g.input('rna_sequencing_core', 'NGS Core Facility, University of Trento',
                       K.CONDITION, source=sequencing_source)
        instrument = g.input('rna_hiseq', 'Illumina HiSeq 2500 for the associated RNA library',
                             K.CONDITION, source=sequencing_source)
        submitted = g.product('rna_library_submitted', 'QC-checked library sent to the HiSeq 2500 facility',
                              K.LIBRARY, state=x.state, inferred=True)
        g.react('submit_rna_library', 'Send the retained RNA-seq library to the sequencing facility',
                S.GENERIC, ((x, R.TEMPLATE), (core, R.CONDITION), (instrument, R.CONDITION)), (submitted,),
                changes_molecule=False, source=sequencing_source)
        g.declare_reviewed_scope((core.id, instrument.id, 'submit_rna_library', submitted.id),
                                 sequencing_source)
        x = submitted
        if aha_present:
            acquisition=('The matched AHARIBO_mESC_2 sample (SRR13452134) reports single-end '
                         'HiSeq 2500. The archive gives a mean of 100.08 bases and a length '
                         'standard deviation of 6.53 for the processed BAM deposit. '
                         'The original acquisition cycles, index read and exact primer '
                         'contacts remain open.')
        else:
            acquisition = 'The sample-level readout for this AHA-minus comparison remains open.'
    if footprints:
        plan = SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
            read_uses={'Read 1': 'Trim the source 5′ adapter and one further 5′ base after short-read '
                                'filtering. Map surviving footprints to the mouse transcriptome.'},
            limitation=acquisition)
    elif aha_present:
        plan = SequencingPlan(
            acquired_roles=('Read 1',),
            read_uses={'Read 1': 'Read associated RNA as antisense to the original transcript '
                                 'in the named SMART-Seq Stranded kit layout.'},
            limitation=acquisition)
    else:
        plan = SequencingPlan(acquisition='unspecified', limitation=acquisition)
    g.sequence(x, plan)
    g.add_source_item(SourceItem(
        'capture_stock_identity', 'Study-specific sBlock formulation',
        'The v260220 AHA003-R manual identifies sBlock RM8 and uses a different, '
        'bead-bound click route. Applicability of the formulation to the published '
        'soluble DBCO-PEG4-biotin capture remains open.'))
    g.cover_source_item(SourceCoverage(
        'capture_stock_identity', 'not applicable',
        reason='Reviewed 2026-12-20: the published eLife v2 Results and Key Resources describe sBlock '
               '(IMMAGINA #SM8) as an anisomycin-based ribosome-stalling drug added at 1× to cells, '
               'lysis and wash buffers. Its proprietary formulation does not enter the RNA, the '
               'DBCO-PEG4-biotin click, the library or the reads, so it does not affect the drawing.'))
    if footprints:
        g.add_source_item(SourceItem(
            'footprint_library_assembly', 'Historical RiboLace module 2 library assembly',
            'The Mod.1 register names RL001_mod2. Its study-era manual and the '
            'occupied adapter and primer contacts remain open. The study reports SE50.'))
    else:
        g.add_source_item(SourceItem(
            'stranded_library_contacts', 'Occupied SMART-Seq Stranded library contacts',
            'Takara 634443 User Manual 022819 Figure 3 supports the regional kit layout. '
            'The study oligo orders and native occupancy remain unassigned.'))
        if aha_present:
            g.add_source_item(SourceItem(
                'rna_sample_acquisition', 'Associated RNA-seq sample and physical read layout',
                RNA_ARCHIVE + '; sample identity, single-end layout and platform only.'))
            g.cover_source_item(SourceCoverage(
                'rna_sample_acquisition', 'modelled', 'submit_rna_library',
                'The RNA archive identifies the matched sample, named library kit and its '
                'single-end HiSeq 2500 layout. It reports variable BAM record length. '
                'Original acquisition cycles remain open.',
            ))
    return g

def stranded_indexed_duplex(insert=None):
    """Regional kit-family view of an intact indexed cDNA molecule."""
    i5 = feature('aharibo.i5', 'sample_index', 'unknown')
    i7 = feature('aharibo.i7', 'sample_index', 'unknown')
    if insert is None:
        insert = Segment('cDNA insert', 'N' * 24, placeholder=True,
                         note='Schematic width; insert length varies')
    parts = [
        Segment('Canonical P5 flow-cell end', P5, inferred=True),
        Segment('i5 sample index', 'N' * 8, placeholder=True, feature=i5),
        Segment('Read 1 priming region', 'N' * 12, placeholder=True),
        insert,
        Segment('Three SMART adapter bases encountered by a candidate Read 2',
                'N' * 3, placeholder=True, inferred=True),
        Segment('Read 2 priming region', 'N' * 12, placeholder=True),
        Segment('i7 sample index', 'N' * 8, placeholder=True, feature=i7),
        Segment('Canonical P7-complement flow-cell end', P7_RC, inferred=True),
    ]
    duplex = Scene.duplex(parts, label='INFERRED — intact kit-family cDNA')
    duplex.note('top', 'Adapter and insert widths are schematic. '
                       'Figure 3 places three SMART-derived bases before the insert in the Read 2 orientation. '
                       'Study index members, exact primer contacts and whether Read 2 was acquired remain open.')
    return duplex



def stranded_pcr1_contacts():
    """Regional contacts on the first cDNA and its reciprocal copy."""
    n6_handle = Segment("scN6-associated priming window", "XXXXXXXX", placeholder=True)
    tso_handle = Segment("SMART adapter-derived priming window", "XXXXXXXX", placeholder=True)
    n6_template, = complement_segments((n6_handle,))
    tso_primer, = complement_segments((tso_handle,))
    view = Scene()
    view.strand("first cDNA", (n6_handle, Segment("cDNA insert", "NNNN", placeholder=True), tso_handle))
    view.anneal("5′ PCR Primer HT", (tso_primer,), to="first cDNA",
                pair=(tso_primer.name, tso_handle.name))
    view.strand("reciprocal copy", (n6_template,), label="scN6-associated end of the reciprocal copy")
    view.anneal("3′ PCR Primer HT", (n6_handle,), to="reciprocal copy",
                pair=(n6_handle.name, n6_template.name))
    return view

def stranded_library(g, rna):
    """Regional kit-family route for the RNA-seq branch named by the article."""
    guide = 'Takara SMART-Seq Stranded Kit 634443, User Manual (022819), Figures 1 and 3 and §V'
    n6 = g.input('smart_scn6', 'SMART scN6 first-strand primer', K.OLIGO, source=guide)
    rt = g.input('smartscribe', 'SMARTScribe reverse transcriptase', K.CATALYST, source=guide)
    tso = g.input('smart_sctso', 'Template-switching contribution of the SMART scTSO Mix',
                  K.OLIGO, source=guide)
    source_interval, = rna.state.strands['recovered RNA'].segs
    copied_interval = Segment('cDNA copied from the recovered RNA interval',
                              'N' * len(source_interval.top), placeholder=True, inferred=True)
    def copied_view(label, *extension):
        view = Scene()
        view.strand('source RNA', (source_interval,), label='Selected local RNA template interval')
        view.anneal('cDNA', (role('scN6-derived end'), copied_interval, *extension),
                    to='source RNA', pair=(copied_interval.name, source_interval.name),
                    label=label)
        return view

    first_view = copied_view('INFERRED — RNA–cDNA hybrid; native ends and bases open')
    first = g.product('stranded_first_copy', 'First-strand cDNA with RNA template',
                      K.MOLECULAR, state=first_view)
    carried_tso = g.product('stranded_carried_sctso', 'TSO in the same first-strand reaction', K.OLIGO)
    g.react('stranded_rt', 'Random priming produces the first cDNA with the TSO already present',
            S.REVERSE_TRANSCRIPTION,
            ((rna,R.TEMPLATE), (n6,R.STRUCTURAL), (tso,R.STRUCTURAL), (rt,R.CATALYST)),
            (first,carried_tso), source=guide)
    nt_tail = role('nontemplated 3′ bases with length and sequence unassigned')
    tailed_view = copied_view('INFERRED — RNA–cDNA hybrid with a nontemplated 3′ extension', nt_tail)
    tailed = g.product('stranded_tailed_cdna', 'First strand with nontemplated 3′ bases',
                       K.MOLECULAR, state=tailed_view, inferred=True)
    g.react('stranded_tail', 'The new cDNA gains nontemplated 3′ bases',
            S.TAILING, ((first,R.TEMPLATE), (rt,R.CATALYST)), (tailed,), source=guide)
    switched_view = copied_view(
        'INFERRED — copied SMART end; original RNA retained', nt_tail,
        role('copied SMART adapter region; exact ends unassigned'))
    switched = g.product('stranded_switched', 'Template-switched cDNA preparation',
                         K.MOLECULAR, state=switched_view)
    g.react('stranded_switch', 'Copy the SMART handle in the same first-strand reaction',
            S.TEMPLATE_SWITCHING, ((tailed,R.TEMPLATE), (carried_tso,R.STRUCTURAL), (rt,R.CATALYST)),
            (switched,), source=guide,
            reason='Both guide options add scTSO Mix and SMARTScribe together before RT. '
                   'The study does not select a fragmentation option or exact ordered TSO.')
    polymerase = g.input('stranded_seqamp', 'SeqAmp DNA polymerase', K.CATALYST, source=guide)

    def amplify(key, template, label, primers, state, output_id, *, enzyme=polymerase, extras=()):
        f, r = primers
        product = g.product(output_id, label, K.MOLECULAR, state=state)
        g.react(key, label, S.PCR,
                ((template,R.TEMPLATE), (f,R.STRUCTURAL), (r,R.STRUCTURAL),
                 (enzyme,R.CATALYST), *extras), (product,),
                geometry=PCRGeometry.unavailable(template.state,
                    reason=('The kit guide assigns regional primer roles to the template-switched cDNA and its reciprocal copy.'
                            if key == 'stranded_pcr1' else
                            'The kit guide assigns a distinct universal mix to the heat-inactivated depletion product.')
                           + ' Study primer orders and occupied contacts remain open.'),
                source=guide)
        return product

    pcr1_5 = g.input('stranded_pcr1_forward', '5′ PCR Primer HT, member unassigned', K.OLIGO, source=guide)
    pcr1_3 = g.input('stranded_pcr1_reverse', '3′ PCR Primer HT, member unassigned', K.OLIGO, source=guide)
    indexed = amplify('stranded_pcr1', switched, 'PCR1 adds the sequencing adapters and indexes',
                       (pcr1_5, pcr1_3), stranded_indexed_duplex(copied_interval), 'stranded_indexed')
    g.annotate(DetailView(
        'stranded_pcr1', 'INFERRED — regional PCR1 contacts',
        'Figure 2 places the 5′ PCR Primer at the SMART adapter region and the 3′ PCR Primer '
        'at the scN6-associated region. The latter contact is shown on the reciprocal DNA copy. '
        'Lengths, ordered bases, distal primer arms and study index members are unassigned.',
        stranded_pcr1_contacts(),
    ))
    purified = clean(g, 'stranded_pcr1_cleanup', indexed,
                     'Recover the first AMPure eluate from PCR1', state=indexed.state)
    rebound = clean(g, 'stranded_second_bead_cleanup', purified,
                    'Bind PCR1 cDNA to fresh AMPure beads and retain the washed beads',
                    state=indexed.state)
    probes = g.input('stranded_scr_probes', 'Mammalian rRNA-directed scR-Probes', K.OLIGO, source=guide)
    zap = g.input('stranded_sczapr', 'scZapR', K.CATALYST, source=guide)
    zap_buffer = g.input('stranded_zapr_buffer', 'ZapR reaction buffer', K.CONDITION, source=guide)
    eluted = g.product('stranded_zapr_input', 'cDNA released in the scZapR preparation',
                       K.MOLECULAR, state=indexed.state)
    beads = g.product('stranded_zapr_beads', 'Magnetically separated AMPure beads', K.WASTE)
    carried_probes = g.product('stranded_zapr_probes', 'scR-Probes present in the transferred mix',
                               K.OLIGO)
    carried_zap = g.product('stranded_zapr_enzyme', 'scZapR present in the transferred mix', K.CATALYST)
    g.react('stranded_zapr_elution', 'Indexed cDNA moves from the beads into the scZapR preparation',
            S.CLEANUP, ((rebound, R.TEMPLATE), (probes, R.STRUCTURAL), (zap, R.CATALYST),
                        (zap_buffer, R.CONDITION)), (eluted, beads, carried_probes, carried_zap),
            source=guide)
    g.discard(beads, 'The supernatant is transferred to a separate PCR strip before digestion.')
    depletion_products = deepcopy(eluted.state)
    depletion_products.strand('ribosomal cDNA fragments', [
        Segment('Ribosomal cDNA cleavage products', '[cut cDNA fragments]', placeholder=True),
    ], label='Separate fragment class; cleavage sites and remaining ends are unassigned.')
    depleted = g.product('stranded_depleted', 'Indexed cDNA with ribosomal cDNA cleavage products',
                          K.MOLECULAR, state=depletion_products)
    g.react('stranded_ribo_depletion', 'Susceptible ribosomal cDNA is cleaved in the transferred liquid',
            S.DIGESTION, ((eluted, R.TEMPLATE), (carried_probes, R.STRUCTURAL),
                          (carried_zap, R.CATALYST)), (depleted,), source=guide)
    g.declare_reviewed_scope(
        ('stranded_pcr1_cleanup', 'stranded_pcr1_cleanup_condition',
         'stranded_second_bead_cleanup', 'stranded_second_bead_cleanup_condition',
         'stranded_zapr_elution', 'stranded_ribo_depletion'),
        'Takara SMART-Seq Stranded Kit 634443, User Manual (022819), §§V.C–D')
    zap_heat = g.input('stranded_zapr_heat', 'Takara guide post-digestion heat treatment',
                       K.CONDITION, source=guide)
    heated = g.product('stranded_zapr_heated', 'Heat-treated Zap reaction with cleaved and intact DNA',
                       K.MOLECULAR, state=depleted.state)
    g.react('stranded_zapr_inactivation', 'Heat inactivates the depletion reaction before PCR2',
            S.THERMAL_TREATMENT, ((depleted, R.TEMPLATE), (zap_heat, R.CONDITION)),
            (heated,), changes_molecule=False, source=guide)
    g.declare_reviewed_scope(('stranded_zapr_heat', 'stranded_zapr_inactivation'),
                             'Takara SMART-Seq Stranded Kit 634443, User Manual (022819), §V.D step 17')
    pcr2_stock = g.input('stranded_pcr2_stock', 'Takara PCR2 master mix with one universal primer pair',
                         K.MOLECULAR, source=guide)
    pcr2_f = g.product('stranded_pcr2_forward', 'First universal primer from the PCR2 stock', K.OLIGO)
    pcr2_r = g.product('stranded_pcr2_reverse', 'Second universal primer from the PCR2 stock', K.OLIGO)
    pcr2_enzyme = g.product('stranded_pcr2_enzyme', 'SeqAmp polymerase from the PCR2 stock', K.CATALYST)
    pcr2_buffer = g.product('stranded_pcr2_buffer', 'SeqAmp CB buffer and water in the PCR2 stock', K.CONDITION)
    g.react('stranded_pcr2_components', 'Identify the primer, catalyst and buffer roles in one PCR2 master mix',
            S.GENERIC, ((pcr2_stock,R.STRUCTURAL),), (pcr2_f, pcr2_r, pcr2_enzyme, pcr2_buffer),
            changes_molecule=False, source=guide)
    g.declare_reviewed_scope(('stranded_pcr2_stock', 'stranded_pcr2_components'),
                             'Takara SMART-Seq Stranded Kit 634443, User Manual (022819), §V.E steps 2–3')
    post_pcr = deepcopy(heated.state)
    post_pcr.strands['top'].label = 'INFERRED — representative intact amplified cDNA'
    post_pcr.strands['bottom'].label = 'INFERRED — complement of the intact product'
    post_pcr.strands['ribosomal cDNA fragments'].label = (
        'Possible co-present cleavage products; PCR does not physically separate them.'
    )
    amplified = amplify('stranded_pcr2', heated, 'PCR2 amplifies surviving library molecules',
                        (pcr2_f, pcr2_r), post_pcr, 'library_product', enzyme=pcr2_enzyme,
                        extras=((pcr2_buffer, R.CONDITION),))
    recovered = clean(g, 'stranded_final_cleanup', amplified, 'Purify amplified library with AMPure beads',
                      state=indexed.state)
    g.declare_reviewed_scope((
        'smart_scn6', 'smart_sctso', 'smartscribe', 'stranded_rt', 'stranded_tail', 'stranded_switch',
        'stranded_seqamp', 'stranded_pcr1_forward', 'stranded_pcr1_reverse', 'stranded_pcr1',
        'stranded_scr_probes', 'stranded_sczapr', 'stranded_zapr_buffer', 'stranded_pcr2',
        'stranded_final_cleanup_condition', 'stranded_final_cleanup',
    ), guide)
    return recovered



PAGE_FILE = 'aharibo.html'


def render_page():
    from page import head, info
    from protocol_views import sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    rna = protocol_graph()
    footprints = graph_for_scope(footprints=True)
    rna_endpoint = 'rna_library_submitted'
    footprint_endpoint = 'footprint_submission'
    rna_plan = rna.sequencing[rna_endpoint]
    footprint_plan = footprints.sequencing[footprint_endpoint]
    start = rna.materials['library_rna_5ng']
    workflow = Workflow(MolecularState('Recovered associated RNA', tuple(start.state.rows())),
                        track_graph=False)
    for endpoint, title, caption in (
        ('stranded_switched', 'Copy the recovered RNA and add the SMART end',
         'The representative local RNA–cDNA pair retains template continuity. '
         'Bases, physical ends and the native priming contact remain open.'),
        ('stranded_indexed', 'Add the sequencing and sample-index regions',
         'PCR1 supplies both library ends in the named kit. Ordered assay primers and '
         'the occupied sites remain open.'),
        ('stranded_depleted', 'Deplete ribosomal cDNA',
         'Selective cleavage reduces the ribosomal class before the retained library is enriched.'),
        ('stranded_final_cleanup_kept', 'Recover the sequencing library after PCR2',
         'The indexed library retains the RNA-derived interval. PCR2 uses a distinct '
         'universal primer mix.'),
    ):
        workflow.react(title, rna.materials[endpoint].state.rows(), name=title, note=caption)
    return '\n'.join((
        head('AHARIBO'), '<main class="wrap"><h1>AHARIBO</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Associated RNA library</h3>',
        read_spec_table((read_spec('Read 1', None, rna_plan.read_uses['Read 1'], 'include'),)),
        sequencing_limitation(rna_plan, 'associated RNA'),
        panel(rna.materials[rna_endpoint].state.rows(),
              caption='INFERRED — representative SMART-Seq Stranded library. The physical '
                      'index orders and occupied sequencing primer remain open.'),
        '<h3>Ribosome-footprint library</h3>',
        read_spec_table((read_spec('Read 1', footprint_plan.read_lengths['Read 1'],
                                   footprint_plan.read_uses['Read 1'], 'include'),)),
        sequencing_limitation(footprint_plan, 'ribosome footprints'),
        info('Private schematic based on the published eLife Methods. The two workflows recover '
             'RNA associated with nascent peptides through capture of the labeled peptide. '
             'INFERRED — the RNA-seq kit diagram shows canonical P5 and P7 ends at the locations '
             'in Takara manual 022819 Figure 3. Exact ordered oligos, study indexes and primer '
             'occupancy remain open.'),
        '<h2>Associated RNA sequencing</h2>',
        '<p>The recovered RNA supplies the first cDNA. PCR1 adds library ends. '
        'The retained cDNA enters ribosomal depletion before PCR2 and final recovery.</p>',
        workflow_panel(workflow),
        '<details><summary>Full associated RNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(rna, rna_endpoint)), '</details>',
        '<details><summary>Associated RNA library sizing and quantification</summary>',
        *(workflow_panel(workflow_from_protocol_graph(
            rna, endpoint, stop_steps={'library_qc'}), reference=True)
          for endpoint in ('library_size_result', 'library_quantity_result')),
        '</details>',
        '<details><summary>SMART-Seq Stranded reference</summary>',
        info('The SMART-Seq Stranded 634443 guide describes Read 1 as antisense to the source RNA. '
             'For paired acquisition, Read 2 is sense and begins with three adapter-derived '
             'nucleotides. This manufacturer comparison represents a paired acquisition '
             'option, while the selected RNA-seq deposit is single-end.'),
        render_annotations(rna, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Separate ribosome-footprint preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(footprints, footprint_endpoint)),
        '</details></main>',
    ))

def protocol_graph():return graph_for_scope()
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=NascentComplex('rna','peptide',('aha1','aha2'));b=a.click_selected(('aha1',))
    c('Clickconsumesonlyselectedpeptideazide',b.azide_sites,('aha2',))
    c('RNAidentityunchangedandnotbiotinylated',(b.rna_id,b.rna_biotin_sites),('rna',()))
    c('Proteolysisretainsbiotinonpeptideremnants',b.proteolyze_selected()['peptide_remnants_with_biotin'],('aha1',))
    try:b.click_selected(('aha1',));bad=False
    except ValueError:bad=True
    c('Cannotreactsameconsumedazidetwice',bad,True)
    g=protocol_graph();r=graph_for_scope(True)
    c('RNAseqdoesnotborrowRPFdigestion','rnase' not in g.steps and 'rnase' in r.steps,True)
    c('RPFpreparationbypassescommonRNAseqwashandduplicatehypotoniclysis','cell_wash' not in r.steps and 'lyse' not in r.steps and r.steps['rnase'].inputs[0].material=='rpf_clarify_kept',True)
    c('RNAseqcaptureswithsolubleligandbeforebeads',g.steps['capture'].inputs[0].material,'clicked_mix')
    c('Actual phenol reagent addition precedes phase separation',g.steps['phenol_mix'].inputs[0].material=='proteolyze_product' and g.steps['phenol'].inputs[0].material=='phenol_mixture',True)
    c('AHAminuscontroldoesnotinventAHAinput','aha' not in graph_for_scope(False,False).materials,True)
    p=Source(sources_root()/'aharibo__10.7554+eLife.59303'/'eLife.59303_v2.xml.txt','get_sources --slugs aharibo__10.7554+eLife.59303')
    if have(c,p,label='publishedsource'):
        t=p.path.read_text();c('SourceexplicitdistinctRNAandproteomicscapture','Mag-DBCO beads' in t and 'dibenzocyclooctyne-PEG4-biotin' in t,True)
    c('Source Proteinase K is a catalyst consumed before phase extraction',g.materials['proteolysis_pk'].kind==K.CATALYST and 'proteolysis_pk' in tuple(z.material for z in g.steps['proteolyze'].inputs),True)
    c('Actual5ngallocationprecedeslibraryfactory',g.steps['stranded_rt'].inputs[0].material,'library_rna_5ng')
    c('RNA stock remainder is unresolved not library input',g.terminals['rna_stock_remainder'].disposition,Disposition.UNRESOLVED)
    c('Ethanol wash follows actual precipitation centrifugation',g.steps['ethanol_add'].inputs[0].material,'precipitation_spin_kept')
    c('Retained analytical-QC remainder is a DNA library',g.materials['library_qc_retained'].kind,K.LIBRARY)
    c('Matched RNA-seq sample has one application read',
      g.sequencing['rna_library_submitted'].acquired_roles, ('Read 1',))
    c('Template switching uses the nontemplated 3′ intermediate',
      g.steps['stranded_switch'].inputs[0].material, 'stranded_tailed_cdna')
    c('First cDNA is depicted against its RNA template',
      g.materials['stranded_first_copy'].state.strands['cDNA'].partner, 'source RNA')
    c('Selected RNA kit molecule preserves the copied insert through PCR1',
      g.materials['stranded_first_copy'].state.strands['cDNA'].segs[1],
      g.materials['stranded_indexed'].state.strands['top'].segs[3])
    c.report()
if __name__=='__main__':selftest()
