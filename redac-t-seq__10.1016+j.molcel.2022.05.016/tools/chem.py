"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, feature, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy,AnnotationSlot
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
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR);r=self.g.product(key+'_remainder',rest,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y



AUTHORITY='AssociatedAMNIHMS1809916/PMC9361928main95–101/231/keyresources1081–1085 plusactualassociatedcorrectionNIHMS1822996PMC9365200. Finalpublishedmain403; noSTAR/vendor/predecessorrecipeequivalence.'
def protocol_graph():
    b=B('RedaC:T-seq selectedWT/NAT10-null reduction preparations',AUTHORITY,'SourceWTHeLatotalRNAafterTRIzol; preparedbiologicalstock, upstreamcultureunassembled');g=b.g
    ko=g.input('nat10_null','SourceNAT10-nullHeLatotalRNAafterseparateTRIzolpreparation; notaliquotofWTstock',K.BIOLOGICAL,primary=True)
    seeds=(('wt',b.x),('null',ko));contributions=[]
    g.add_source_item(SourceItem('correction','Actualassociatedcorrection10.1016/j.molcel.2022.06.022 changescryo-EMFig7Fnonacetylatedcomplexhydrogenbond2.1to2.1or2.7angstrom afterrefinement.','InspectedbodydoesnotstateNGS/reductionrecipechange; notcompletefinal/AMrecipeequivalence. No cryo-EMatomgeometry inheritedintoRNAreductionmodel.'))
    g.add_source_item(SourceItem('kit_catalogue','Associatedmain231rRNAE7850/libraryE7760 versusKeyResourcesrRNAE6310L/libraryE7770S.','Both retained; actualusedkitvariant/wholekitcomponentsunassembled, no silentcatalogueorcurrentvendorequivalence.'))
    g.add_source_item(SourceItem('specificity','Associatedmain95–101NaBH4→tetrahydro-ac4C linkedtoC:Treadmismatches; NaBH4reactswithothermodifiedRNAs andconversionisincomplete.','SelectedWTandNAT10-nullsourcepreparations areindependentbiologicalstocks. Untreatedinputvariantfiltering/genotypecomparison arecomputational, notphysicalpurificationofac4C orabsolutestoichiometryproof. AcidicNaCNBH3ac4C-seq/TGIRTrecipe not imported.'))
    for key,start in seeds:
        b.x=start
        b.op(key+'_dnase','SourceTurboDNaseItreatmentbefore1ugselection',inputs=(b.cat(key+'_dnase_stock','ActualTurboDNaseI, dose/formulationunassembled'),),product='SourceDNase-treatedtotalRNApreparation, residualDNA/recoveryunassigned')
        b.aliquot(key+'_one_ug','Actual1ugDNase-treatedRNAforribodepletion','Actual1ugRNAselected','ActualuntransferredDNase-treatedRNAstock')
        b.op(key+'_ribodeplete','SourceNEBNextrRNAdepletion, mainE7850/keyresourceE6310L unresolved',inputs=(b.stock(key+'_ribodeplete_inventory','Actualhistoricalribodepletionreagentinventory; completeenzyme/probe/formulationandproductfractionsunassembled'),),product='SourceribodepletedRNApreparation; rRNA/offtarget/recoveryfractionsunassembled')
        converted=g.product(key+'_reduced','SourceNaBH4-treatedfragmentedRNAclasses; fullmodification/yield/distributionunassembled',K.MOLECULAR,chemical_state={'source_reduction_class':'ac4C→tetrahydro-ac4C inreactedsubset','base_identity_scope':'ModifiedCresidueclass, notliteralRNA C→U substitution','conversion':'Incomplete/unreacted/otherNaBH4-reactiveRNAclassesunassembled','fragment_class':'Sourceapprox100–200bp wording, notvalidatedsizepurity'})
        g.react(key+'_reduce','Source100mMNaBH4/20ul/55Cdark1h; openlidsevery10min',S.MAGIC,((b.x,R.TEMPLATE),b.stock(key+'_nabh4','ActualNaBH4chemicalcontribution100mM'),b.cond(key+'_reduce_conditions','Actual20ul55Cdark1h/10minventingprogramme')),(converted,),reason='SourcechemicalreductionplusRNAfragmentationcompoundboundary; occupiedmodificationpositions/stereochemistry/atommap/yields/offproductsunassembled. NoNaCNBH3substitution.');b.x=converted
        b.clean(key+'_precipitate','Source.3MNaOAc5.5/2.5xethanolprecipitation',inputs=(b.stock(key+'_linear_acrylamide','Actual15ugmllinearacrylamidemolecularcarrier'),))
        b.aliquot(key+'_library_input','ActualsourcekitRNAinputallocation; quantityunassigned','SelectedtreatedRNAforlibrarypreparation','AnyuntransferredtreatedRNAstock; amount/fateunassigned')
        inventory=g.input(key+'_kit_inventory','ActualhistoricalNEBNextUltraIIDirectionalRNAkitinventory; mainE7760/keyresourceE7770S, packaging/stockcounts/formulationunassembled',K.MOLECULAR)
        enzyme=g.product(key+'_kit_rt','ActualRTcatalystclasswithinlibraryreagentinventory; exactidentityunassembled',K.CATALYST)
        nt=g.product(key+'_kit_nt','Actualcopied-DNAnucleotideinventoryofkit; preciseformulationunassembled',K.MOLECULAR)
        oligos=g.product(key+'_kit_oligos','Actualkitoligoinventory; counts/polymer/wholebodies/endsandindexassignmentunassembled',K.OLIGO,chemical_state={'sample_identity':feature('redac.sample_'+key,'sample_index','unknown',note='Sourcemultiplexedsampleidentity; exactindexarchitecture/sequence/coordinateunassembled')})
        other=g.product(key+'_kit_other','Otheractuallibrarykitreagents/conditions; fullreactionorderingunassembled',K.MOLECULAR)
        g.react(key+'_kit_components','Inventorydecompositiononly, notclaimedonepremixoradditionalfreshsupplies',S.GENERIC,((inventory,R.TEMPLATE),),(enzyme,nt,oligos,other),changes_molecule=False)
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
        second = g.product(key+'_second_strand', 'Representative second-strand cDNA product',
                           K.MOLECULAR, state=Scene.duplex([
                               Segment('cDNA duplex body, sequence unspecified', 'XXXXXX', placeholder=True)
                           ]))
        g.react(key+'_second_strand_synthesis', 'INFERRED — produce double-stranded cDNA',
                S.EXTENSION, ((first,R.TEMPLATE), synthesis, (other,R.STRUCTURAL)), (second,),
                source='NEB E7760 and E7770 manufacturer protocols, Second Strand cDNA Synthesis.')
        b.x = second
        b.op(key+'_library_finish', 'Complete the NEBNext library from double-stranded cDNA',
             inputs=((other,R.STRUCTURAL), (oligos,R.STRUCTURAL)),
             product='DNA sequencing library; exact adapter, strand selection and PCR geometry unresolved',
             reason='Both named kit families produce duplex cDNA. Their second-strand chemistry '
                    'and strand-selection consequences differ, leaving the full original route open.')
        b.aliquot(key+'_pool_input','Actualselectedmultiplexingcontribution; volume/proportionunassigned','Actualsourcegenotypelibrarycontribution','Anyuntransferredpreparedlibrarystock')
        contributions.append(b.x)
    others=g.input('other_biological_library_contributions','Otheractualbiologicalreplicatelibrarycontributions; source2biologicalreplicatesmentioned, exactpools/stocks/volumesunassembled',K.MOLECULAR)
    pool=g.product('multiplexed_library_pool','ActualHiSeqmultiplexedlibrarypool; ratiosandreplicateallocationsunassigned',K.MOLECULAR)
    g.react('multiplex','Sourcephysicalmultiplexingofpreparedlibraries, noequimolarassumption',S.POOL,tuple((x,R.TEMPLATE)for x in contributions)+((others,R.TEMPLATE),),(pool,));b.x=pool
    b.aliquot('loading','ActualHiSeqloadingallocation; amountunassigned')
    lib=g.product('library','SourceRedaC:T-seqRNA-derivedDNApool; wholemolecules/readlandingunassembled',K.LIBRARY)
    g.react('load','SourceHiSeq2500/TruSeqV4paired-end126cycles',S.GENERIC,((b.x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib,SequencingPlan(limitation='Associatedmain231HiSeq2500TruSeqV4paired-end126cyclesassourcewording; exactindexmasks/primerlanding/wholelibrarystrandorientationunassembled. C:TmappingobservationnotliteralRNA C→U conversion; untreated/genotypefilteringcomputational.'))
    g.annotate(SourceDiscrepancy(
        'wt_library_build', 'Two kit numbers identify different library chemistries',
        (SourceClaim('Associated manuscript STAR Methods, RedaC:T-seq preparation',
                     'E7760, NEBNext Ultra II Directional RNA.'),
         SourceClaim('Associated manuscript Key Resources Table',
                     'E7770S, which NEB identifies as the non-directional kit.')),
        'The schematic shows first- and second-strand synthesis common to both kit families.',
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
    from protocol_views import render_annotations

    graph = protocol_graph()
    return '\n'.join((
        head('RedaC:T-seq'), '<main class="wrap"><h1>RedaC:T-seq</h1>',
        '<p><a href="01_redac-t-seq.html">Research notes</a></p>',
        info('Private schematic of the separate wild-type and NAT10-null HeLa RNA preparations. '
             'The cDNA duplex is a kit-family reference with unresolved strand marking.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>Wild-type library preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'wt_pool_input_selected')),
        '<h2>NAT10-null library preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'null_pool_input_selected')),
        info('The resulting libraries enter the multiplexed HiSeq 2500 pool. '
             'Index assignments and primer placement remain open.'),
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
