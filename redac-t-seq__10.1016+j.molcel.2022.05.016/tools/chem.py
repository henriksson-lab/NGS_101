"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
from illumina import NEBNEXT_HAIRPIN, NEBNEXT_UNIVERSAL_PRIMER, P7, P7_RC, TRUSEQ_READ2
import seqprimers as sp
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,inputs=()):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(inputs),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y



AUTHORITY=('Published Mol Cell article (version-of-record PDF, supplied as mmc9) STAR Methods '
           '"NaBH4 treatment and RedaC:T-seq library preparation" and Key Resources Table, matching '
           'associated manuscript PMC9361928; correction PMC9365200. No STAR/vendor/predecessor recipe equivalence.')
FINISH_REFERENCE = ('NEB E7760 and E7770 manufacturer manuals, sections 4.6–4.8: USER '
                    'treatment and PCR enrichment with NEBNext Multiplex Oligos')
PRIMER_REFERENCE = ('NEB E7335 Index Primers Set 1 manual v8.0, p. 5; standard vendor chemistry, '
                    'study oligo kit and index member unnamed')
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

RRNA_SOURCE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_003286.4&rettype=fasta&retmode=text'
# NCBI RefSeq NR_003286.4 human 18S rRNA, positions 1801–1869 (3′ end). The article and
# Figure S2B report a ~25% C:T mismatch at ac4C1842 in residual 18S reads after ribodepletion.
RRNA_18S_1801_1869 = 'ACTTGACTATCTAGAGGAAGTAAAAGTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTA'
FRAGMENT_START = 1801
AC4C_POSITION = 1842


def rrna_parts(*, rna=True, site=None, acetylated=True):
    """Representative 18S fragment 1801–1869 split at position 1842."""
    seq = RRNA_18S_1801_1869
    at = AC4C_POSITION - FRAGMENT_START
    if seq[at] != 'C' or seq[at-2:at+3] != 'TCCGT':
        raise ValueError('NR_003286.4 position 1842 must be the C of UCCGU')
    convert = (lambda x: x.replace('T', 'U')) if rna else (lambda x: x)
    if site is None:
        site = ('reduced ac4C1842' if acetylated else 'C1842 (no ac4C)', 'C')
    return (Segment('18S 1801–1841', convert(seq[:at]), inferred=True),
            Segment(site[0], site[1], inferred=True),
            Segment('18S 1843–1869', convert(seq[at+1:]), inferred=True))


def rna_state(label, *, acetylated, reduced):
    site = (('reduced ac4C1842' if reduced else 'ac4C1842') if acetylated else 'C1842 (no ac4C)', 'C')
    sc = Scene()
    sc.strand('RNA', list(rrna_parts(site=site)), label=label)
    return sc


def cdna_parts(*, acetylated):
    """First-strand cDNA copied from the representative fragment (5′→3′)."""
    left, site, right = rrna_parts(rna=False, acetylated=acetylated)
    copied = 'A' if acetylated else 'G'
    return (Segment('cDNA of 18S 1843–1869', revcomp(right.top), inferred=True),
            Segment('A copied opposite reduced ac4C1842' if acetylated else 'G copied opposite C1842',
                    copied, inferred=True),
            Segment('cDNA of 18S 1801–1841', revcomp(left.top), inferred=True))


def sense_parts(*, acetylated):
    """Second-strand (RNA-sense) DNA: reduced ac4C reads as T, unmodified C as C."""
    left, _, right = rrna_parts(rna=False, acetylated=acetylated)
    return (left, Segment('T at 18S 1842 (C:T)' if acetylated else 'C at 18S 1842',
                          'T' if acetylated else 'C', inferred=True), right)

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
        acetylated = key == 'wt'
        b.op(key+'_dnase','Digest residual DNA in the RNA preparation before aliquoting',
             S.DIGESTION if key == 'wt' else S.MAGIC,inputs=(b.cat(key+'_dnase_stock','ActualTurboDNaseI, dose/formulationunassembled'),),product='SourceDNase-treatedtotalRNApreparation, residualDNA/recoveryunassigned')
        b.aliquot(key+'_one_ug','Actual1ugDNase-treatedRNAforribodepletion','Actual1ugRNAselected','ActualuntransferredDNase-treatedRNAstock')
        b.op(key+'_ribodeplete','Deplete rRNA from the selected RNA aliquot using the study-listed kit',inputs=(b.stock(key+'_ribodeplete_inventory','Actualhistoricalribodepletionreagentinventory; completeenzyme/probe/formulationandproductfractionsunassembled'),),product='SourceribodepletedRNApreparation; rRNA/offtarget/recoveryfractionsunassembled',
             state=rna_state('INFERRED — residual 18S rRNA fragment region 1801–1869 after ribodepletion', acetylated=acetylated, reduced=False))
        converted=g.product(key+'_reduced','SourceNaBH4-treatedfragmentedRNAclasses; fullmodification/yield/distributionunassembled',K.MOLECULAR,
                            state=rna_state('INFERRED — representative fragment after NaBH4; ac4C1842 reduced' if acetylated else 'INFERRED — representative fragment after NaBH4; C1842 unmodified in NAT10-null RNA', acetylated=acetylated, reduced=True),chemical_state={'source_reduction_class':'ac4C→tetrahydro-ac4C inreactedsubset','base_identity_scope':'ModifiedCresidueclass, notliteralRNA C→U substitution','conversion':'Incomplete/unreacted/otherNaBH4-reactiveRNAclassesunassembled','fragment_class':'Sourceapprox100–200bp wording, notvalidatedsizepurity'})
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
        rt_state.strand('first cDNA strand', list(cdna_parts(acetylated=acetylated)),
                        label='INFERRED — first-strand cDNA; RNA template not drawn')
        rt_state.note('first cDNA strand', 'Reduced ac4C directs A into the cDNA, which later reads as C:T.'
                      if acetylated else 'Unmodified C1842 directs G into the cDNA.')
        first = g.product(key+'_first_strand', 'First-strand cDNA and RNA-containing RT preparation',
                          K.MOLECULAR, state=rt_state)
        g.react(key+'_library_build', 'Reverse-transcribe the selected treated RNA',
                S.REVERSE_TRANSCRIPTION, ((b.x,R.TEMPLATE), (enzyme,R.CATALYST),
                 (nt,R.STRUCTURAL), (oligos,R.STRUCTURAL),
                 b.cond(key+'_rt48','Source 48 °C reverse-transcription step')), (first,))
        synthesis = b.cat(key+'_second_strand_enzyme',
                          'Second-strand synthesis enzyme activity common to the two candidate kit families')
        duplex = Construct(sense_parts(acetylated=acetylated), name='Representative cDNA duplex')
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
        # Standard vendor chemistry (AGENTS.md 2026-12-20): both candidate kits ligate the
        # NEBNext Adaptor for Illumina supplied with the separate NEBNext Multiplex Oligos.
        # The study names neither the oligo kit nor the adapter; the bases are inferred.
        adapter_scene = Scene()
        adapter_body = Segment('INFERRED — NEBNext Adaptor hairpin body', NEBNEXT_HAIRPIN[:-1],
                               inferred=True)
        adapter_tip = Segment('NEBNext Adaptor 3′ T', NEBNEXT_HAIRPIN[-1], inferred=True)
        adapter_scene.strand('adapter', [adapter_body, adapter_tip],
                             label='INFERRED — NEBNext Adaptor for Illumina (vendor reference)',
                             mod5='p')
        adapter_scene.ligation_end('adapter', adapter_tip.name, kind='cohesive',
                                   polarity='3-prime', owner='adapter')
        adapter = g.input(key+'_library_adapter',
                          'INFERRED — NEBNext Adaptor from a separate NEBNext oligo kit',
                          K.ADAPTER, inferred=True, source=ligation_source, state=adapter_scene)
        ligase = g.product(key+'_ligation_master', 'Reference NEBNext Ultra II Ligation Master Mix',
                           K.CATALYST, inferred=True, source=ligation_source)
        enhancer = g.product(key+'_ligation_enhancer', 'Reference NEBNext Ligation Enhancer',
                             K.CONDITION, inferred=True, source=ligation_source)
        finish_supplies = g.product(key+'_remaining_finishing_supplies', 'Other kit finishing supplies',
                                    K.MOLECULAR, inferred=True)
        g.react(key+'_ligation_components', 'Identify the ligation reagents within the kit inventory',
                S.GENERIC, ((other, R.TEMPLATE),), (ligase, enhancer, finish_supplies), changes_molecule=False)
        terminal_t = Segment('NEBNext Adaptor 3′ T', 'T', inferred=True)
        terminal_a = prepared.state.strands['top'].segs[-1]
        window = Construct((
            Segment('NEBNext Adaptor stem', NEBNEXT_HAIRPIN[-20:-1], inferred=True),
            terminal_t, *duplex, terminal_a,
            Segment('NEBNext Adaptor stem (opposite end)', NEBNEXT_HAIRPIN[:19], inferred=True),
        ), name='INFERRED — NEBNext Adaptor stems sealed to both cDNA ends')
        adapted_view = ligation_product_scene(window, duplex.segments[0].name, terminal_a.name,
                                              label=window.name)
        adapted_view.note('top', 'Window on the paired adaptor stems; the hairpin loops with their U lie outside.')
        adapted = g.product(key+'_adapter_ligated', 'Representative adapter-ligated DNA preparation',
                            K.MOLECULAR, inferred=True, state=adapted_view)
        g.react(key+'_adapter_ligation', 'INFERRED — ligate adapters to the end-prepared cDNA',
                S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL),
                             (ligase, R.CATALYST), (enhancer, R.CONDITION)),
                (adapted,), source=ligation_source,
                geometry=AdapterLigationGeometry.known(
                    'cohesive', adapter_scene, prepared.state,
                    statement='INFERRED — vendor reference: the NEBNext Adaptor 3′ T faces the '
                              'cDNA 3′ dA. The study oligo kit, index set and sealed junction '
                              'remain unassigned.'))
        b.x = adapted
        user = g.product(key+'_user_enzyme', 'Reference USER enzyme', K.CATALYST, inferred=True,
                         source=FINISH_REFERENCE)
        pcr_master = g.product(key+'_pcr_master', 'Reference NEBNext Ultra II Q5 Master Mix', K.CATALYST,
                               inferred=True, source=FINISH_REFERENCE)
        g.react(key+'_finishing_components', 'Identify the USER enzyme and PCR master mix in the kit inventory',
                S.GENERIC, ((finish_supplies, R.TEMPLATE),), (user, pcr_master), changes_molecule=False)
        b.op(key+'_user', 'INFERRED — open the adaptor loops at the uracil', S.DIGESTION,
             inputs=((user, R.CATALYST),), state=adapted_view, source=FINISH_REFERENCE,
             product='Adapter-ligated cDNA with opened adaptor loops')
        universal = g.input(key+'_universal_primer', 'INFERRED — NEBNext Universal PCR Primer', K.OLIGO,
                            inferred=True, source=PRIMER_REFERENCE,
                            state=Construct([Segment('NEBNext Universal PCR Primer', NEBNEXT_UNIVERSAL_PRIMER,
                                                     inferred=True)], 'NEBNext Universal PCR Primer'))
        index = Segment('NEBNext i7 index, member unassigned', 'N' * 6, placeholder=True, inferred=True,
                        feature=feature('redac.sample_'+key, 'sample_index', 'unknown',
                                        note='Study multiplexing index; member unassigned'))
        index_primer = g.input(key+'_index_primer', 'INFERRED — NEBNext index primer, member unassigned',
                               K.OLIGO, inferred=True, source=PRIMER_REFERENCE,
                               state=Construct([Segment('P7', P7, inferred=True), index,
                                                Segment('Read 2 arm', TRUSEQ_READ2, inferred=True)],
                                               'NEBNext index primer'))
        library = Construct((
            Segment('NEBNext Universal primer arm', NEBNEXT_UNIVERSAL_PRIMER[:-1], inferred=True),
            terminal_t, *duplex, terminal_a,
            Segment('Index primer arm complement', revcomp(TRUSEQ_READ2)[1:], inferred=True),
            replace(index, name='i7 index complement'),
            Segment('P7 complement', P7_RC, inferred=True),
        ), name='INFERRED — amplified NEBNext cDNA library')
        amplified = Scene.duplex(list(library), label=library.name)
        amplified.note('top', 'Both candidate kits give this end structure. In E7760 only the first-strand '
                              'copy amplifies; with E7770 both orientations do.')
        b.op(key+'_library_finish', 'INFERRED — amplify the opened library with the universal and index primers',
             S.PCR, inputs=((universal, R.STRUCTURAL), (index_primer, R.STRUCTURAL), (pcr_master, R.CATALYST)),
             state=amplified, source=FINISH_REFERENCE,
             product='Amplified cDNA library with P5, P7 and the sample index',
             geometry=PCRGeometry.unavailable(
                 adapted_view, reason='The window shows the adaptor stems only; the opened arm '
                 'contacts on each strand and the selected strand differ between the two kits.'))
        b.aliquot(key+'_pool_input','Actualselectedmultiplexingcontribution; volume/proportionunassigned','Actualsourcegenotypelibrarycontribution','Anyuntransferredpreparedlibrarystock')
        contributions.append(b.x)
    others=g.input('other_biological_library_contributions','Otheractualbiologicalreplicatelibrarycontributions; source2biologicalreplicatesmentioned, exactpools/stocks/volumesunassembled',K.MOLECULAR)
    pool=g.product('multiplexed_library_pool','ActualHiSeqmultiplexedlibrarypool; ratiosandreplicateallocationsunassigned',K.MOLECULAR,
                   state=contributions[0].state)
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
                '_ligation_components', '_adapter_ligation', '_finishing_components', '_user',
                '_universal_primer', '_index_primer')),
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
        library=Construct(lib.state.strands['top'].segs, 'INFERRED — wild-type NEBNext cDNA library'),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1']),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 126, 'Read 2': 126},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=WT_DEPOSITS,
        limitation='Associated Methods report paired-end reads of 126 bases. '
                   'Two matched wild-type HeLa deposits store 126 bases per mate. '
                   'Read primer contacts follow the inferred NEBNext adaptor arms; the index member '
                   'and index-read acquisition are not reported.'))
    g.cover_source_item(SourceCoverage('specificity', 'modelled', 'wt_reduce'))
    g.cover_source_item(SourceCoverage(
        'kit_catalogue', 'modelled', 'wt_library_finish',
        reason='Reviewed 2026-12-21: STAR Methods (E7760, E7850) and Key Resources Table (E7770S, '
               'E6310L) still disagree; the conflict is declared as published discrepancies. Both '
               'candidates are standard NEBNext Ultra II RNA kits (2026-12-20 standard vendor rule), '
               'so the schematic draws the steps and final NEBNext adaptor/primer structure they '
               'share, inferred from the E7760/E7770 manuals and E7335 primer table, and leaves '
               'second-strand dUTP marking and strand selection open.'))
    g.annotate(SourceDiscrepancy(
        'wt_library_build', 'Two kit numbers identify different library chemistries',
        (SourceClaim('Published STAR Methods, RedaC:T-seq preparation (also associated manuscript)',
                     'E7760, NEBNext Ultra II Directional RNA.'),
         SourceClaim('Published Key Resources Table (also associated manuscript PMC9361928)',
                     'The table labels E7770S directional. NEB lists E7770 in its non-directional family.')),
        'The schematic shows cDNA synthesis, cleanup and end preparation shared by both kit families.',
        'Both catalog numbers are printed by the study. NEB documents dUTP marking of the '
        'second strand for E7760.',
        'The used kit, second-strand marking, and strand selection remain unresolved.',
        slot=AnnotationSlot.INTRO,
    ))
    g.annotate(SourceDiscrepancy(
        'wt_ribodeplete', 'Two rRNA depletion kits are listed',
        (SourceClaim('Published STAR Methods, RedaC:T-seq preparation (also associated manuscript)',
                     'E7850, which NEB identifies as the bacterial rRNA depletion kit.'),
         SourceClaim('Published Key Resources Table (also associated manuscript)',
                     'E6310L, which NEB identifies as the human/mouse/rat kit.')),
        'The schematic uses a source-named depletion boundary without assigning its probe mix.',
        'The catalog numbers refer to distinct products with different target organisms.',
        'The study-used depletion reagent remains unresolved.',
        slot=AnnotationSlot.INTRO,
    ))
    g.annotate(SourceDiscrepancy(
        'load', 'Two read lengths are reported for the RedaC:T-seq libraries',
        (SourceClaim('Published STAR Methods, RedaC:T-seq preparation',
                     'Paired-end reads of 126 bases each.'),
         SourceClaim('Published Table S1 (mmc2), Sequencing_experiments_summary and depth sheets',
                     '125bp PE for samples CX1–CX4.')),
        'The schematic follows the matched SRA deposits, which store 126 bases per mate.',
        'The two published statements differ by one base; the deposits agree with the Methods.',
        'Whether Table S1 reports trimmed or usable length is not stated.',
        slot=AnnotationSlot.INTRO,
    ))
    return g


PAGE_FILE = 'redac-t-seq.html'


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head('RedaC:T-seq'), '<main class="wrap" data-protocol-complete="true"><h1>RedaC:T-seq</h1>',
        '<p>Sodium borohydride reduces N4-acetylcytidine (ac4C) in RNA. Reverse transcription then '
        'places A opposite the reduced base, so the site reads as C-to-T in the library. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the representative RNA is human 18S rRNA positions 1801–1869 (RefSeq '
             'NR_003286.4) around ac4C1842, a site the study reads in residual 18S reads. The cDNA '
             'synthesis, end preparation, NEBNext adaptor and PCR primers are standard NEBNext '
             'chemistry shared by the two kits the study names; the kit used, strand selection and '
             'index member remain open.'),
        AnnotationSlot.INTRO,
        '<h2>From rRNA-depleted wild-type HeLa RNA to the amplified library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'wt_library_finish_product', stop_steps={'wt_ribodeplete'})),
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
        SequencingReadout(
            'library',
            caption='INFERRED — wild-type NEBNext cDNA library with standard read and index primer contacts.',
            note='Both mates map RNA-derived cDNA and are scored for C-to-T mismatches at reference '
                 'cytidines. The analysis compares wild-type calls with untreated and NAT10-null '
                 'libraries to remove mismatches from other sources. Two matched wild-type HiSeq 2500 '
                 'deposits store 126 bases per mate.',
            reads=(SourceRead('Read 1', 126, 'cDNA from one fragment end', 'include'),
                   SourceRead('Read 2', 126, 'cDNA from the opposite end', 'include'))),
        AnnotationSlot.AFTER_WORKFLOW,
        '<p class="research-notes"><a href="01_redac-t-seq.html">Research notes</a></p></main>',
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
    v=sources_root()/Path(__file__).resolve().parents[1].name/'1-s2.0-S109727652200483X-mmc9.pdf.txt'
    if have(c,Source(v,'Published Mol Cell VOR PDF (mmc9); ref/MANIFEST.md')):
        t=' '.join(v.read_text().split())
        c('Published VOR keeps both kit numbers and 126 cycles',
          all(x in t for x in ('Cat. #: E7850','Cat. #: E7760','Cat#:E7770S','Cat#:E6310L',
                               'reverse transcription step performed at 48','sequenced for 126 cycles')),True)
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2022.05.016')):
        t=''.join(p.read_text().split());c('Literalreductionconditions','100mMNaBH4ina20μlvolumeat55°Cinthedarkfor1hr'in t,True);c('Actuallinearacrylamidecarrier','15μg/mllinearacrylamide(carrier)'in t,True);c('LiteralRT48','reversetranscriptionstepperformedat48°C'in t,True)
    c('Publishable',g.publication_problems(),[])
    c('WT reduced ac4C1842 reads as T in the second strand',
      g.materials['wt_second_strand'].state.strands['top'].segs[1].top, 'T')
    fa=sources_root()/Path(__file__).resolve().parents[1].name/'refseq-NR_003286.4.fasta'
    if have(c,Source(fa,RRNA_SOURCE)):
        seq=''.join(fa.read_text().split('\n',1)[1].split())
        c('NR_003286.4 positions 1801–1869 as drawn',seq[FRAGMENT_START-1:],RRNA_18S_1801_1869)
    c.report()
if __name__=='__main__':selftest()
