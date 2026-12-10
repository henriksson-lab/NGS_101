"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
from seqprimers import read_spec, read_spec_table
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,inputs=()):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR);r=self.g.product(key+'_remainder',rest,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y



AUTHORITY='AssociatedAMNIHMS1809916/PMC9361928main95–101/231/keyresources1081–1085 plusactualassociatedcorrectionNIHMS1822996PMC9365200. Finalpublishedmain403; noSTAR/vendor/predecessorrecipeequivalence.'
END_PREP_REFERENCE = ("NEB E7760/E7765 manual v7.0_4/25, §4.4–4.5, and NEB E7770 manual, "
                      "Workflow and §4.4–4.5, rRNA-depleted RNA: common cDNA recovery and end preparation")
REDAC_METHODS = 'RedaC:T-seq preparation and analysis, associated manuscript PMC9361928 lines 229–231 and 289–295.'
WT_DEPOSITS = tuple(
    DepositedReadLayout(
        run, (('Read 1', 126), ('Read 2', 126)),
        f'https://www.ebi.ac.uk/ena/browser/view/{run}',
    )
    for run in ('SRR13119874', 'SRR13119876')
)
def protocol_graph():
    b=B('RedaC:T-seq selectedWT/NAT10-null reduction preparations',AUTHORITY,'SourceWTHeLatotalRNAafterTRIzol; preparedbiologicalstock, upstreamcultureunassembled');g=b.g
    ko=g.input('nat10_null','SourceNAT10-nullHeLatotalRNAafterseparateTRIzolpreparation; notaliquotofWTstock',K.BIOLOGICAL,primary=True)
    seeds=(('wt',b.x),('null',ko));contributions=[]
    g.add_source_item(SourceItem('correction','Actualassociatedcorrection10.1016/j.molcel.2022.06.022 changescryo-EMFig7Fnonacetylatedcomplexhydrogenbond2.1to2.1or2.7angstrom afterrefinement.','InspectedbodydoesnotstateNGS/reductionrecipechange; notcompletefinal/AMrecipeequivalence. No cryo-EMatomgeometry inheritedintoRNAreductionmodel.'))
    g.add_source_item(SourceItem('kit_catalogue','Associatedmain231rRNAE7850/libraryE7760 versusKeyResourcesrRNAE6310L/libraryE7770S.','Both retained; actualusedkitvariant/wholekitcomponentsunassembled, no silentcatalogueorcurrentvendorequivalence.'))
    g.add_source_item(SourceItem('specificity','Associatedmain95–101NaBH4→tetrahydro-ac4C linkedtoC:Treadmismatches; NaBH4reactswithothermodifiedRNAs andconversionisincomplete.','SelectedWTandNAT10-nullsourcepreparations areindependentbiologicalstocks. Untreatedinputvariantfiltering/genotypecomparison arecomputational, notphysicalpurificationofac4C orabsolutestoichiometryproof. AcidicNaCNBH3ac4C-seq/TGIRTrecipe not imported.'))
    g.cover_source_item(SourceCoverage(
        'correction', 'not applicable',
        reason='The correction concerns cryo-EM refinement and figure labels. '
               'It supplies no library or readout step for the selected RNA assay.',
    ))
    for key,start in seeds:
        b.x=start
        b.op(key+'_dnase','Digest residual DNA in the RNA preparation before aliquoting',
             S.DIGESTION if key == 'wt' else S.MAGIC,inputs=(b.cat(key+'_dnase_stock','ActualTurboDNaseI, dose/formulationunassembled'),),product='SourceDNase-treatedtotalRNApreparation, residualDNA/recoveryunassigned')
        b.aliquot(key+'_one_ug','Actual1ugDNase-treatedRNAforribodepletion','Actual1ugRNAselected','ActualuntransferredDNase-treatedRNAstock')
        b.op(key+'_ribodeplete','Deplete rRNA from the selected RNA aliquot using the study-listed kit',inputs=(b.stock(key+'_ribodeplete_inventory','Actualhistoricalribodepletionreagentinventory; completeenzyme/probe/formulationandproductfractionsunassembled'),),product='SourceribodepletedRNApreparation; rRNA/offtarget/recoveryfractionsunassembled')
        converted=g.product(key+'_reduced','SourceNaBH4-treatedfragmentedRNAclasses; fullmodification/yield/distributionunassembled',K.MOLECULAR,chemical_state={'source_reduction_class':'ac4C→tetrahydro-ac4C inreactedsubset','base_identity_scope':'ModifiedCresidueclass, notliteralRNA C→U substitution','conversion':'Incomplete/unreacted/otherNaBH4-reactiveRNAclassesunassembled','fragment_class':'Sourceapprox100–200bp wording, notvalidatedsizepurity'})
        reductant = b.stock(key+'_nabh4', 'Sodium borohydride molecular reagent')
        reaction = b.cond(key+'_reduce_conditions', 'Source alkaline reduction and coincident fragmentation conditions')
        g.react(key+'_reduce', 'Reduce ac4C and fragment RNA in the same treatment', S.CHEMICAL_CONVERSION,
                ((b.x, R.TEMPLATE), reductant, reaction), (converted,),
                source='Associated manuscript RedaC:T-seq preparation and published follow-up PMC9676198.')
        b.x = converted
        b.clean(key+'_precipitate','Source.3MNaOAc5.5/2.5xethanolprecipitation',inputs=(b.stock(key+'_linear_acrylamide','Actual15ugmllinearacrylamidemolecularcarrier'),))
        b.aliquot(key+'_library_input','ActualsourcekitRNAinputallocation; quantityunassigned','SelectedtreatedRNAforlibrarypreparation','AnyuntransferredtreatedRNAstock; amount/fateunassigned')
        inventory=g.input(key+'_kit_inventory','ActualhistoricalNEBNextUltraIIDirectionalRNAkitinventory; mainE7760/keyresourceE7770S, packaging/stockcounts/formulationunassembled',K.MOLECULAR)
        enzyme=g.product(key+'_kit_rt','ActualRTcatalystclasswithinlibraryreagentinventory; exactidentityunassembled',K.CATALYST)
        nt=g.product(key+'_kit_nt','Actualcopied-DNAnucleotideinventoryofkit; preciseformulationunassembled',K.MOLECULAR)
        oligos=g.product(key+'_kit_oligos','Actualkitoligoinventory; counts/polymer/wholebodies/endsandindexassignmentunassembled',K.OLIGO,chemical_state={'sample_identity':feature('redac.sample_'+key,'sample_index','unknown',note='Sourcemultiplexedsampleidentity; exactindexarchitecture/sequence/coordinateunassembled')})
        prep_enzyme = g.product(key+'_kit_end_prep_enzyme', 'Reference end-prep enzyme mix',
                               K.CATALYST, inferred=True, source=END_PREP_REFERENCE)
        prep_buffer = g.product(key+'_kit_end_prep_buffer', 'Reference end-prep reaction buffer',
                               K.CONDITION, inferred=True, source=END_PREP_REFERENCE)
        other=g.product(key+'_kit_other','Otheractuallibrarykitreagents/conditions; fullreactionorderingunassembled',K.MOLECULAR)
        g.react(key+'_kit_components','Inventorydecompositiononly, notclaimedonepremixoradditionalfreshsupplies',S.GENERIC,((inventory,R.TEMPLATE),),(enzyme,nt,oligos,prep_enzyme,prep_buffer,other),changes_molecule=False)
        rt_state = Scene()
        rt_state.strand('RNA template', [Segment('reduced RNA and remaining modifications',
                                                 'XXXXXX', placeholder=True)])
        rt_state.strand('first cDNA strand', [Segment('RNA-derived DNA sequence',
                                                      'XXXXXX', placeholder=True)])
        first = g.product(key+'_first_strand', 'First-strand cDNA and RNA-containing RT preparation',
                          K.MOLECULAR, state=rt_state)
        g.react(key+'_library_build', 'Reverse-transcribe the selected treated RNA at 48 °C',
                S.REVERSE_TRANSCRIPTION, ((b.x,R.TEMPLATE), (enzyme,R.CATALYST),
                 (nt,R.STRUCTURAL), (oligos,R.STRUCTURAL),
                 b.cond(key+'_rt48','Source 48 °C reverse-transcription step')), (first,))
        synthesis = b.cat(key+'_second_strand_enzyme',
                          'Second-strand synthesis enzyme activity common to the two candidate kit families')
        duplex = Construct([
            Segment('cDNA duplex body, sequence unspecified', 'XXXXXX', placeholder=True),
        ])
        second = g.product(key+'_second_strand', 'Representative second-strand cDNA product',
                           K.MOLECULAR, state=Scene.duplex(list(duplex)))
        g.react(key+'_second_strand_synthesis', 'INFERRED — produce double-stranded cDNA',
                S.EXTENSION, ((first,R.TEMPLATE), synthesis, (other,R.STRUCTURAL)), (second,),
                source='NEB E7760 and E7770 manufacturer protocols, Second Strand cDNA Synthesis.')
        b.x = second
        cleaned = b.clean(
            key+'_second_strand_cleanup', 'INFERRED — recover the double-stranded cDNA eluate',
            inputs=(b.stock(key+'_second_strand_beads', 'Reference cDNA cleanup beads',
                            K.SELECTION, R.SELECTION, source=END_PREP_REFERENCE, inferred=True),),
        )
        prepared = g.product(
            key+'_end_prepared', 'Representative end-prepared cDNA', K.MOLECULAR, inferred=True,
            state=dA_tailed_scene(EndPreparedDuplex(
                duplex, five_prime_phosphate=None, overhang_inferred=True),
                label='Prepared cDNA with opposed 3′ dA overhangs'),
        )
        g.react(key+'_end_prepare', 'INFERRED — repair and dA-tail the recovered cDNA', S.END_REPAIR,
                ((cleaned, R.TEMPLATE), (prep_enzyme, R.CATALYST), (prep_buffer, R.CONDITION)),
                (prepared,), source=END_PREP_REFERENCE,
                reason='The two named kit references share this handoff. '
                       'Study-specific end-group measurements and second-strand marking remain open.')
        ligation_source = 'Reference NEB E7760 and E7770 manufacturer manuals, section 4.6.'
        adapter = g.input(key+'_library_adapter', 'NEBNext adapter from a separate oligo kit',
                          K.ADAPTER, inferred=True, source=ligation_source)
        ligase = g.product(key+'_ligation_master', 'Reference NEBNext Ultra II Ligation Master Mix',
                           K.CATALYST, inferred=True, source=ligation_source)
        enhancer = g.product(key+'_ligation_enhancer', 'Reference NEBNext Ligation Enhancer',
                             K.CONDITION, inferred=True, source=ligation_source)
        finish_supplies = g.product(key+'_remaining_finishing_supplies', 'Other kit finishing supplies',
                                    K.MOLECULAR, inferred=True)
        g.react(key+'_ligation_components', 'Identify the ligation reagents within the kit inventory',
                S.GENERIC, ((other, R.TEMPLATE),), (ligase, enhancer, finish_supplies), changes_molecule=False)
        adapted = g.product(key+'_adapter_ligated', 'Representative adapter-ligated DNA preparation',
                            K.MOLECULAR, inferred=True)
        g.react(key+'_adapter_ligation', 'INFERRED — ligate adapters to the end-prepared cDNA',
                S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL),
                             (ligase, R.CATALYST), (enhancer, R.CONDITION)),
                (adapted,), source=ligation_source,
                geometry=AdapterLigationGeometry.unavailable(
                    'Both candidate kit references continue into adapter ligation. '
                    'The separate study oligo kit and sealed junction remain unassigned.',
                    prepared.state))
        b.x = adapted
        b.op(key+'_library_finish', 'Complete the library from adapter-ligated DNA',
             inputs=((finish_supplies,R.STRUCTURAL), (oligos,R.STRUCTURAL)),
             product='DNA sequencing library; exact strand selection and PCR geometry unresolved',
             reason='The two candidate kits differ in second-strand chemistry and downstream strand '
                    'selection. Study USER pathway and indexed PCR remain open.')
        b.aliquot(key+'_pool_input','Actualselectedmultiplexingcontribution; volume/proportionunassigned','Actualsourcegenotypelibrarycontribution','Anyuntransferredpreparedlibrarystock')
        contributions.append(b.x)
    others=g.input('other_biological_library_contributions','Otheractualbiologicalreplicatelibrarycontributions; source2biologicalreplicatesmentioned, exactpools/stocks/volumesunassembled',K.MOLECULAR)
    pool=g.product('multiplexed_library_pool','ActualHiSeqmultiplexedlibrarypool; ratiosandreplicateallocationsunassigned',K.MOLECULAR)
    g.react('multiplex','Sourcephysicalmultiplexingofpreparedlibraries, noequimolarassumption',S.POOL,tuple((x,R.TEMPLATE)for x in contributions)+((others,R.TEMPLATE),),(pool,));b.x=pool
    acquisition_source = REDAC_METHODS
    instrument = g.input('hiseq_2500', 'HiSeq 2500 with TruSeq V4.0 chemistry',
                         K.CONDITION, source=acquisition_source)
    lib = g.product('library', 'Multiplexed RNA-derived DNA library on the HiSeq 2500',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the multiplexed library for paired-end acquisition',
            S.GENERIC, ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'load'), acquisition_source)
    g.declare_reviewed_scope(
        ('source', 'nat10_null', 'other_biological_library_contributions', 'multiplex', lib.id),
        'Associated RedaC:T-seq STAR Methods, PMC9361928 line 231, separately extracted HeLa '
        'RNA inputs, biological replicates and multiplexed acquisition.')
    for key, _ in seeds:
        g.declare_reviewed_scope(
            tuple(key + suffix for suffix in (
                '_kit_components', '_second_strand_enzyme', '_second_strand_synthesis',
                '_second_strand_cleanup', '_second_strand_cleanup_condition',
                '_second_strand_beads', '_end_prepare', '_library_adapter',
                '_ligation_components', '_adapter_ligation')),
            REDAC_METHODS + ' Comparative operations only. ' + END_PREP_REFERENCE
            + ' Section 4.6 in both guides describes ligation. '
              'The selected kit, adapter geometry and subsequent native handoff remain open.',
        )
        g.declare_reviewed_scope(
            tuple(key + suffix for suffix in (
                '_dnase_stock', '_dnase', '_one_ug', '_ribodeplete_inventory', '_ribodeplete',
                '_nabh4', '_reduce_conditions', '_reduce', '_linear_acrylamide',
                '_precipitate_condition', '_precipitate')),
            'Associated RedaC:T-seq STAR Methods, PMC9361928 line 231, DNase treatment, '
            'rRNA depletion, reduction and precipitation. Exact rRNA kit identity remains open.')
        g.declare_reviewed_scope(
            tuple(key + suffix for suffix in (
                '_library_input', '_kit_inventory', '_rt48', '_library_build',
                '_library_finish', '_pool_input')),
            'Associated RedaC:T-seq STAR Methods, PMC9361928 line 231, RNA library preparation '
            'with the reported RT substitution and multiplexing. Divergent kit records and '
            'study-specific downstream steps remain open.')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map cDNA fragments and score C-to-T mismatches.',
                   'Read 2': 'Map the opposite mate and score mismatches in the same analysis.'},
        deposited_reads=WT_DEPOSITS,
        limitation='Associated Methods report paired-end acquisition for 126 cycles. '
                   'Two matched wild-type HeLa deposits store 126 bases per mate. '
                   'The programmed cycle mask, acquired indexes and primer landing remain open. '
                   'C:T observation and genotype filtering are downstream analysis.'))
    g.cover_source_item(SourceCoverage('specificity', 'modelled', 'wt_reduce'))
    g.annotate(SourceDiscrepancy(
        'wt_library_build', 'Two kit numbers identify different library chemistries',
        (SourceClaim('Associated manuscript STAR Methods, RedaC:T-seq preparation',
                     'E7760, NEBNext Ultra II Directional RNA.'),
         SourceClaim('Associated manuscript Key Resources Table, PMC9361928',
                     'The table labels E7770S directional. NEB lists E7770 in its non-directional family.')),
        'The schematic shows cDNA synthesis, cleanup and end preparation shared by both kit families.',
        'Both catalog numbers are printed by the study. NEB documents dUTP marking of the '
        'second strand for E7760.',
        'The used kit, second-strand marking, and strand selection remain unresolved.',
        slot=AnnotationSlot.INTRO,
    ))
    g.annotate(SourceDiscrepancy(
        'wt_ribodeplete', 'Two rRNA depletion kits are listed',
        (SourceClaim('Associated manuscript STAR Methods, RedaC:T-seq preparation',
                     'E7850, which NEB identifies as the bacterial rRNA depletion kit.'),
         SourceClaim('Associated manuscript Key Resources Table',
                     'E6310L, which NEB identifies as the human/mouse/rat kit.')),
        'The schematic uses a source-named depletion boundary without assigning its probe mix.',
        'The catalog numbers refer to distinct products with different target organisms.',
        'The study-used depletion reagent remains unresolved.',
        slot=AnnotationSlot.INTRO,
    ))
    return g


PAGE_FILE = 'redac-t-seq.html'


def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return '\n'.join((
        head('RedaC:T-seq'), '<main class="wrap"><h1>RedaC:T-seq</h1>',
        '<p><a href="01_redac-t-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates provide sequence for mapping RNA fragments and scoring mismatches '
        'at reference cytidines. Reduction of ac4C changes pairing during reverse '
        'transcription. The analysis compares C-to-T calls with untreated and NAT10-null '
        'libraries to account for other sources of mismatches. Each of the two matched '
        'wild-type HiSeq 2500 deposits stores 126 bases per mate.</p>',
        info('INFERRED — the cDNA duplex and its dA-tailed ends show geometry shared by '
             'the two cited kit families. Study-specific strand marking and adapter '
             'contacts remain open.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From rRNA-depleted wild-type HeLa RNA to adapter-ligated cDNA</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'wt_adapter_ligated', stop_steps={'wt_ribodeplete'})),
        '<details><summary>Mate assignments and wild-type archive records</summary>',
        read_spec_table((read_spec(role, None, plan.read_uses[role], 'include')
                         for role in plan.acquired_roles), plan.limitation),
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Full wild-type preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'wt_pool_input_selected')),
        '</details>',
        '<details><summary>Independent NAT10-null comparison library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'null_pool_input_selected')),
        '</details>',
        '<details><summary>Multiplexed library acquisition</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps={'wt_pool_input', 'null_pool_input'})),
        '</details>',
        '</main>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('IndependentbiologicalRNAstockinputs',set(m.id for m in g.materials.values()if m.primary),{'source','nat10_null'})
    c('WTNaBH4issourcechemicalcontribution',g.steps['wt_reduce'].inputs[1].role,R.STRUCTURAL)
    c('NullNaBH4comesafteritsownribodepletion',g.steps['null_reduce'].inputs[0].material,'null_ribodeplete_product')
    c('Actualcarrierincorporatedduringprecipitation',g.steps['wt_precipitate'].inputs[2].material,'wt_linear_acrylamide')
    c('LibrarycopiesselectedreducedRNA',g.steps['wt_library_build'].inputs[0].material,'wt_library_input_selected')
    c('Knownunassembledkitoligoclassesexposed',tuple(g.materials[k+'_kit_oligos'].kind for k in ('wt','null')),(K.OLIGO,K.OLIGO))
    c('Bothgenotypelibrariescontributetopool',tuple(x.material for x in g.steps['multiplex'].inputs[:2]),('wt_pool_input_selected','null_pool_input_selected'))
    c('NoacidicNaCNBH3reagentimported',all('nacnbh3'not in m.id for m in g.materials.values()),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2022.05.016_PMC9361928.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2022.05.016')):
        t=''.join(p.read_text().split());c('Literalreductionconditions','100mMNaBH4ina20μlvolumeat55°Cinthedarkfor1hr'in t,True);c('Actuallinearacrylamidecarrier','15μg/mllinearacrylamide(carrier)'in t,True);c('LiteralRT48','reversetranscriptionstepperformedat48°C'in t,True)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
