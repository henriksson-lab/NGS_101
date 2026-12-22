"""Private source-owned endogenous-DPC preparation; published main319 instance."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, Workflow, complement_segments, feature
import illumina as il
import seqprimers as sp
from dumbbell import Dumbbell
from protocol_graph import (Highlight, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceCoverage, SourceItem, SequencingPlan, Terminal, Disposition,
                            SourceClaim, SourceDiscrepancy, AnnotationSlot)
from pcr import PCRStrandContact, StrandPCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import reported_adapter_end
TITLE='DPC-seq endogenous crosslinks, technical-preparation component'
AUTHORITY = ('Published PMC11098753, DPC-seq Methods; Carnie and Stingele, '
             'Protocol Exchange v1, DOI 10.21203/rs.3.pex-2562/v1, DNA library preparation.')
TECHNICAL_POOL_SOURCE = ('Protocol Exchange v1, DPC-Seq DNA library preparation, step 1; '
                         'published DPC-seq Methods describe pooled technical triplicates.')
PROTOCOL_EXCHANGE = 'https://www.researchgate.net/publication/378280586_DPC-seq_enables_genome-wide_monitoring_of_DNA-protein_crosslink_induction_and_repair'

E7645 = 'NEB NEBNext Ultra II DNA Library Prep manual E7645/E7103, rev 8b4c7f67ccca4b4a805ceed982ef49b6, Fig. 1 and §§1–3'
DPC_RUNS = (
    ('ERR12706034', 'wt_0h_1', '50.35 ± 1.62', '50.48 ± 1.24'),
    ('ERR12706035', 'wt_0h_2', '50.33 ± 1.65', '50.44 ± 1.40'),
    ('ERR12706036', 'wt_0h_3', '50.32 ± 1.72', '50.45 ± 1.39'),
)
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
DU = il.NEBNEXT_HAIRPIN_DU_POS
INSERT = Construct([Segment('Selected DPC fraction DNA', 'N' * 24, placeholder=True)])
INDEX = feature('dpc_seq_sample_index', 'sample_index', 'unknown')


def hairpin_oligo():
    n, seq = HAIRPIN.stem_len, HAIRPIN.sequence
    end = len(seq) - HAIRPIN.overhang_3_len
    return Construct([
        Segment('5′ stem', seq[:n], inferred=True),
        Segment('Read 2-side loop', seq[n:DU], inferred=True),
        Segment('dU', seq[DU:DU + 1], inferred=True),
        Segment('Read 1-side loop', seq[DU + 1:end - n], inferred=True),
        Segment('3′ stem', seq[end - n:end], inferred=True),
        Segment('3′ dT', HAIRPIN.overhang_3, inferred=True),
    ], name='NEBNext Adaptor for Illumina (USER hairpin)')


def opened_scene():
    """USER-opened adaptor on both ends of one DPC fragment (Y-shaped duplex)."""
    r1, r2 = il.NEBNEXT_ARM_READ1, il.NEBNEXT_ARM_READ2
    n = HAIRPIN.stem_len

    def arms(insert, suffix=''):
        return [Segment('Read 1 fork' + suffix, r1[:-n - 1], inferred=True),
                Segment('Read 1-side stem' + suffix, r1[-n - 1:-1], inferred=True),
                Segment('Adaptor dT' + suffix, r1[-1], inferred=True),
                *insert,
                Segment('Insert dA' + suffix, 'A'),
                Segment('Read 2-side stem' + suffix, r2[:n], inferred=True),
                Segment('Read 2 fork' + suffix, r2[n:], inferred=True)]
    upper = arms(list(INSERT))
    lower = arms(complement_segments(list(INSERT)), ' (lower)')
    scene = Scene()
    scene.strand('upper', upper, label='INFERRED — USER-opened adaptor on the upper strand',
                 mod5='OH', mod3='OH')
    scene.anneal('lower', lower, to='upper',
                 pair=(lower[3].name, upper[3].name),
                 unpaired=('Read 1 fork (lower)', 'Read 2 fork (lower)'),
                 label='INFERRED — USER-opened adaptor on the lower strand', mod5='OH', mod3='OH')
    return scene


P5_ARM = il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)]
UNIVERSAL_PRIMER = Construct((
    Segment('P5 flow-cell arm', P5_ARM, inferred=True),
    Segment('Read 1 arm', il.TRUSEQ_READ1, inferred=True),
), name='NEBNext Universal PCR Primer')
INDEX_PRIMER = Construct((
    Segment('P7 flow-cell arm', il.P7, inferred=True),
    Segment('i7 index window', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('Read 2 arm', il.TRUSEQ_READ2, inferred=True),
), name='NEBNext Index Primer')
FINAL_LIBRARY = Construct((
    Segment('P5 from the universal primer', P5_ARM, inferred=True),
    Segment('Read 1 site from the adaptor', il.TRUSEQ_READ1, inferred=True),
    Segment('Selected DPC fraction DNA', 'N' * 24, placeholder=True),
    Segment('Insert dA', 'A'),
    Segment('Read 2 site from the adaptor and index primer', il.INDEX1_PRIMER, inferred=True),
    Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('P7 from the index primer', il.P7_RC, inferred=True),
), name='INFERRED — NEBNext-indexed DPC-seq library')
SEQ_PRIMERS = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1'])


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','SourceRPE1technicalreplicate,seeded160000cells/welland24h1percentFBSsynchronization; actualharvestcountunassigned',K.BIOLOGICAL,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(key,label,kind,**kw),role)
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def op(key,label,kind,inputs=(),product='Sourcephysicalmixturewithresidualsubstrates/reagents; exactgeometryandcompletionunassigned',*,state=None,**kw):
        nonlocal x
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Sourcehistoricalkitcomponent/internalworkupandwholeproductgeometryunassembled.'
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept','Physicallyretainedsourcefraction;recovery/carryoverunassigned',K.MOLECULAR);w=g.product(key+'_waste','Sourcephysicallyremovedworkupfraction',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Sourcephysicalworkup,noperfectmolecularselectivity.');x=a
    def aliquot(key, label, rest, *, conditions=()):
        nonlocal x
        used = g.product(key + '_used', label, K.MOLECULAR, state=x.state)
        remainder = g.product(key + '_rest', rest, K.MOLECULAR)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE), *conditions), (used, remainder),
                changes_molecule=False)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, rest))
        x = used
    def qc(key,label):
        nonlocal x
        a=g.product(key+'_kept','ProductionpreparationafterseparateQCaliquot',K.MOLECULAR);q=g.product(key+'_sample',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,q));g.mark_terminal(Terminal(q.id,Disposition.QC,label));x=a
    op('induce','Formaldehyde crosslinks proteins to DNA in the cells',S.CROSS_LINKING,(cond('formaldehyde','1.75 mM formaldehyde for 1 h; collected immediately (no 6 h recovery)'),),product='SourceFA-treatedcellswithcovalentDPCsandotherlesions;nohomogeneouscrosslinkformationassumed')
    clean('pbs_wash','SourcetwicePBSwashandcellcollection')
    op('lysis','Lyse the cells in SDS buffer',S.PERMEABILIZATION,(cond('lysis_condition','150 µL 2% SDS, 20 mM Tris pH 7.5; snap-freeze, store −80 °C, thaw 55 °C 5 min at 1,200 rpm'),),product='Sourcemixeddenaturinglysate;solubleandDPC/proteinmaterialnotyetphysicallypartitioned')
    op('sonicate','Shear the lysate DNA',S.FRAGMENTATION,(cond('sonication_condition','Covaris E220evo, 130 µL microTUBE, one 120 s cycle'),))
    op('dilute','Dilute the sheared lysate',S.GENERIC,(cond('dilution','Transfer to 1.5 mL tube and add 270 µL 2% SDS, 20 mM Tris pH 7.5'),))
    control=g.product('input_10percent','Source10percenttotallysatephysicalInputaliquot',K.MOLECULAR);production=g.product('production_90percent','Sourceproductionlysateremainder',K.MOLECULAR);g.react('input_split','Physical10percentInputvsproductionremainder',S.SPLIT,((x,R.TEMPLATE),),(control,production));x=production
    ic=g.input('genejet_condition','SourceGeneJETGenomicDNAPurificationKit',K.CONDITION);inputdna=g.product('input_dna','SourceextractedInputDNAcontrol;laterlibrary/preparationpathunassembled',K.MOLECULAR);iw=g.product('input_waste','SourceGeneJETworkupfraction',K.WASTE);g.react('input_extract','Actual10percentInputDNAextraction,notallQCorsequencedbydefault',S.CLEANUP,((control,R.TEMPLATE),(ic,R.CONDITION)),(inputdna,iw));g.discard(iw,'Sourcekitphysicalworkup.');g.mark_terminal(Terminal(inputdna.id,Disposition.UNRESOLVED,'ExtractedInputcontrolisrealphysicalmaterial; laterlibraryscopeunassigned.'))
    pc=g.input('precipitate_condition','Source400ul200mMKCl/20mMTris7.5,ice5min/fullspeed4C5min',K.CONDITION);pellet=g.product('dpc_pellet','Sourceprotein/DPC-richpelletwithpossibleunlinkedDNAcarryover',K.MOLECULAR);soluble=g.product('soluble_dna','Sourcesoluble-DNAsupernatanttransferredforquantification',K.MOLECULAR);g.react('precipitate','Precipitate protein and DPCs with KCl',S.CLEANUP,((x,R.TEMPLATE),(pc,R.CONDITION)),(pellet,soluble));x=pellet
    sr=g.input('soluble_rnase_enzyme','Source0.2mgmlDNase-freeRNaseAinSOLUBLEtube',K.CATALYST);sc=g.input('soluble_rnase_condition','Source37C30min',K.CONDITION);sd=g.product('soluble_rnase_product','SourceRNase-treatedsolubleDNApreparationwithRNAfragments',K.MOLECULAR);g.react('soluble_rnase','SourceindependentsolublefractionRNasetreatment',S.DIGESTION,((soluble,R.TEMPLATE),(sr,R.CATALYST),(sc,R.CONDITION)),(sd,))
    sq=g.product('soluble_qubit','SourceQubitHSanalyticalaliquotfromsolubleDNA;allocationunassigned',K.QC);srest=g.product('soluble_remainder','Sourceunmeasuredsolublepreparationremainder',K.MOLECULAR);g.react('soluble_qc','SeparateactualQubitaliquotfromentiresolublestock',S.SPLIT,((sd,R.TEMPLATE),),(sq,srest));g.mark_terminal(Terminal(sq.id,Disposition.QC,'SourcequantificationforDPCratio'));g.mark_terminal(Terminal(srest.id,Disposition.UNRESOLVED,'SourceunmeasuredsolubleDNAisnotimplicitlydiscarded/returnedtoproduction.'))
    for i in range(1,4):clean('wash'+str(i),'Re-dissolve and re-precipitate the DPC pellet (wash '+str(i)+')')
    op('proteinase','Digest the crosslinked proteins with proteinase K',S.DEPROTEINIZATION,(stock('proteinase_k','SourceProteinaseK'),),product='SourceproteolyzedDPC-richpreparationwithDNA/proteinfragments/residualconjugates;notprovedchemicalreversalofthecrosslink')
    op('bsa','Add BSA and chill',S.GENERIC,(stock('bsa_stock','SourceBSAphysicalproteincontribution',K.MOLECULAR,R.STRUCTURAL),))
    cold=g.input('cold_spin_condition','Sourcefullspeed4C5min',K.CONDITION);dna=g.product('released_supernatant','SourcecollectedDNA-containingsupernatantafterproteinprecipitation',K.MOLECULAR);res=g.product('post_pk_pellet','Sourceco-separatedresidualprecipitate',K.MOLECULAR);g.react('post_pk_spin','SourcephysicalsupernatantcollectionafterBSA/coldspin',S.CLEANUP,((x,R.TEMPLATE),(cold,R.CONDITION)),(dna,res));g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'Sourcecollectssupernatant;remainingpelletlaterfateunassigned.'));x=dna
    op('rnase','Digest RNA in the crosslinked fraction',S.DIGESTION,(stock('rnase_a','SourcefreshRNaseAinsourceDPCtube'),))
    qc('qubit','SourceQubitHSaliquotfromcrosslinkedDNA;ratioanalysisnotphysicalfractionation')
    companions = g.input(
        'other_technical_contributions',
        'Quantified DPC-DNA aliquots from the other technical preparations of this biological replicate',
        K.MOLECULAR, source=TECHNICAL_POOL_SOURCE)
    pooled_dpc = g.product('technical_dpc_pool', 'Equimolar technical DPC-DNA pool', K.MOLECULAR)
    g.react('pool_technical_dpc', 'Combine quantified technical DPC fractions before precipitation',
            S.POOL, ((x, R.TEMPLATE), (companions, R.TEMPLATE)), (pooled_dpc,),
            changes_molecule=False, source=TECHNICAL_POOL_SOURCE)
    g.declare_reviewed_scope((companions.id, 'pool_technical_dpc'), TECHNICAL_POOL_SOURCE)
    x = pooled_dpc
    aliquot('library_dna','Source50ngDPC-fractionDNAselectedforlibraryconstruction','UntransferredcrosslinkedDNAstock;amount/laterfateunassigned')
    op('precipitate_dna1','Precipitate 50 ng DNA with glycogen carrier',S.GENERIC,(stock('glycogen1','Glycogen carrier (1 µL)',K.MOLECULAR,R.STRUCTURAL),cond('ethanol1','300 mM sodium acetate, 2.5× ethanol')))
    clean('ethanol1_clean','Sourceethanolprecipitationphysicalrecovery/resuspend20ulnuclease-freewater;carrier/carryoverunassigned')
    op('gel_stain','Separate the DNA on an agarose gel stained with SYBR Gold',S.GENERIC,(stock('sybr_gold','SourceSYBR-GoldDNAbindingdyemolecularcontribution;amountunassigned',K.MOLECULAR,R.STRUCTURAL),cond('gel_condition','1% agarose gel, SYBR Gold stain')),product='Sourcegel-separated/stainedDNAwithbound/freedyestatesunassembled;noassumedquantitativedyeremoval')
    aliquot('gel_band','Excise the 400–1,000 bp DNA smear','Unselectedgelregions/material;laterfateunassigned')
    op('gel_elute','Elute the DNA from the gel slices',S.GENERIC,(cond('gel_extraction_buffer','500 µL 10 mM Tris pH 8, 1 mM EDTA, 0.02% SDS; rotate 4 °C overnight'),),product='Sourcegelslices/bufferwithdiffusedandresidualDNA/dyecarrierclasses')
    fc=g.input('spinx_condition','SourceSpin-X14000g10min4C',K.CONDITION);flow=g.product('spinx_eluate','SourcecollectedDNA-containingcolumneluate',K.MOLECULAR);gel=g.product('spinx_residual','Sourcecolumn/gelresidualmaterial',K.MOLECULAR);g.react('spinx','PhysicalSpin-Xeluateseparation',S.CLEANUP,((x,R.TEMPLATE),(fc,R.CONDITION)),(flow,gel));g.mark_terminal(Terminal(gel.id,Disposition.UNRESOLVED,'Residualgel/columnfractionnotassumedfullyDNA-free.'));x=flow
    op('precipitate_dna2','Precipitate the gel-eluted DNA again',S.GENERIC,(stock('glycogen2','Fresh glycogen carrier (1 µL)',K.MOLECULAR,R.STRUCTURAL),cond('ethanol2','300 mM sodium acetate, 2.5× ethanol')))
    clean('ethanol2_clean','SourcephysicalDNAprecipitation/resuspend50ulwater')
    end_prep = dA_tailed_scene(EndPreparedDuplex(INSERT, five_prime_phosphate=True),
                              label='Representative E7645 end-prepared fragment')
    op('kit_end_prep','INFERRED — E7645 end repair, phosphorylation and dA-tailing',S.END_REPAIR,
       (stock('kit_end_prep_mix','NEBNext Ultra II End Prep mix'),),state=end_prep,
       source=E7645)
    hairpin = hairpin_oligo()
    geometry = reported_adapter_end(
        'NEBNext Adaptor for Illumina', kind='cohesive', polarity='3-prime',
        terminal_sequence=hairpin.top()[-1], body_sequence=hairpin.top()[:-1],
        substrate_scenes=(x.state,), inferred=True,
        statement='INFERRED — the 1:10 adaptor dilution follows the E7645 table for the '
                  'NEBNext hairpin adaptor; its 3′ dT pairs with the insert dA.',
    )
    closed = Dumbbell(INSERT, HAIRPIN.sequence, HAIRPIN.sequence,
                      name='INFERRED — hairpin adaptor ligated to both ends',
                      left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len)
    op('kit_adapter_ligation','INFERRED — ligate the NEBNext hairpin adaptor to both dA-tailed ends',
       S.LIGATION,(stock('kit_adapter','NEBNext Adaptor for Illumina, diluted 1:10',
                         K.ADAPTER,R.STRUCTURAL,state=hairpin),
                   stock('kit_ligase','NEBNext Ultra II Ligation Master Mix')),
       geometry=geometry,state=closed,source=E7645)
    op('kit_user','INFERRED — USER excises the dU and opens both hairpin loops',S.DIGESTION,
       (stock('kit_user_enzyme','USER enzyme supplied with the NEBNext adaptor', inferred=True),),
       state=opened_scene(), source=E7645)
    recovery_source = ('Protocol Exchange v1, DNA library preparation step 34, specifies no '
                       'additional kit size selection. E7645 guide §3B describes the cleanup.')
    recovery = g.input('kit_pre_pcr_recovery', 'Adapter-ligation cleanup without kit size selection',
                       K.SELECTION, source=recovery_source)
    recovered = g.product('kit_pre_pcr_kept', 'Adapter-bearing DNA retained for PCR',
                          K.MOLECULAR, state=x.state, inferred=True)
    byproducts = g.product('kit_pre_pcr_removed', 'Separated cleanup fraction', K.WASTE)
    g.react('kit_pre_pcr', 'INFERRED — recover the ligated DNA without kit size selection',
            S.CLEANUP, ((x, R.TEMPLATE), (recovery, R.SELECTION)), (recovered, byproducts),
            source=recovery_source)
    g.discard(byproducts, 'Separated material from the no-size-selection kit cleanup.')
    x = recovered
    prep = g.input('kit_pcr_preparation', 'Guide NEBNext Ultra II Q5 Master Mix',
                   K.MOLECULAR, source=E7645, inferred=True)
    poly = g.product('kit_polymerase', 'Polymerase in the Q5 Master Mix', K.CATALYST, inferred=True)
    nts = g.product('kit_nucleotides', 'Nucleotides in the Q5 Master Mix', K.MOLECULAR, inferred=True)
    g.react('pcr_components', 'Identify co-present roles of the guide Q5 Master Mix',
            S.GENERIC, ((prep, R.TEMPLATE),), (poly, nts), changes_molecule=False, source=E7645)
    primers = g.input('kit_primer_supply', 'NEBNext Multiplex Oligos for Illumina; set unassigned',
                      K.MOLECULAR, inferred=True, source=E7645)
    f = g.product('kit_forward', 'NEBNext Universal PCR Primer',
                  K.OLIGO, state=UNIVERSAL_PRIMER, inferred=True, source=E7645)
    r = g.product('kit_reverse', 'NEBNext Index Primer; i7 member unassigned',
                  K.OLIGO, state=INDEX_PRIMER, inferred=True, source=E7645)
    g.react('pcr_primer_components', 'Identify the two primer roles in the selected supply',
            S.GENERIC, ((primers, R.TEMPLATE),), (f, r), changes_molecule=False, source=E7645)
    amplified = Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name)
    op('pcr', 'INFERRED — seven PCR cycles add P5, P7 and the i7 index', S.PCR,
       ((poly, R.CATALYST), (nts, R.NUCLEOTIDES), (f, R.STRUCTURAL), (r, R.STRUCTURAL)),
       state=amplified, geometry=StrandPCRGeometry(
           x.state,
           (PCRStrandContact('upper', r.id, INDEX_PRIMER, len(il.NEBNEXT_ARM_READ2) + 1),
            PCRStrandContact('lower', r.id, INDEX_PRIMER, len(il.NEBNEXT_ARM_READ2) + 1)),
           'INFERRED — the Index Primer 3′ end spans the insert dA and the opened Read 2 arm on '
           'either strand; the Universal Primer anneals to the copy of the Read 1 arm.',
           symmetric_species=False))
    op('kit_complete','Completehistoricalkitpost-PCRprocessing;internalworkupandfractionsunassembled',S.MAGIC,(cond('kit_postprocessing','Sourcehistoricalkitcompletion'),), state=x.state)
    retained = g.product('final_qc_kept', 'Production library retained for molar normalization', K.MOLECULAR, state=x.state)
    qubit_sample = g.product('final_qubit_sample', 'Library aliquot for Qubit', K.QC)
    tape_sample = g.product('final_tapestation_sample', 'Library aliquot for TapeStation', K.QC)
    g.react('final_qc', 'Withdraw separate analytical samples from the library',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, qubit_sample, tape_sample))
    measurements = []
    for key, sample, instrument, name in (
        ('final_qubit', qubit_sample, 'Qubit', 'DNA quantity measurement'),
        ('final_tapestation', tape_sample, 'TapeStation', 'Fragment size measurement'),
    ):
        device = g.input(key + '_instrument', instrument, K.CONDITION)
        assayed = g.product(key + '_assayed', 'Measured analytical aliquot', K.QC)
        observation = g.product(key + '_observation', name, K.CONDITION)
        g.react(key, name, S.GENERIC, ((sample, R.TEMPLATE), (device, R.CONDITION)),
                (assayed, observation), changes_molecule=False)
        g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical aliquot.'))
        measurements.append((observation, R.CONDITION))
    x = retained
    aliquot('normalized_aliquot', 'Select a library contribution for equimolar pooling',
            'Untransferred production library; amount and subsequent fate unassigned',
            conditions=measurements)
    other=g.input('other_library_stocks','Otherindependentlysource-preparedlibrariesforequimolarsequencingpool;preparation/provenanceoutsidecurrenttechnical-replicategraph',K.LIBRARY);oa=g.product('other_normalized_aliquots','Sourceothernormalizedlibraryaliquots',K.LIBRARY);ore=g.product('other_library_remainder','Untransferredotherlibrarystocks',K.LIBRARY);g.react('other_library_aliquots','Sourceactualother-libraryaliquotselectionforpool',S.SPLIT,((other,R.TEMPLATE),),(oa,ore));g.mark_terminal(Terminal(ore.id,Disposition.UNRESOLVED,'Otherlibrarystockremainder,notsilentlyconsumed.'))
    lib=g.product('library','SourceequimolarpooledNovaSeqsequencinglibrary',K.LIBRARY,state=x.state);g.react('pool','Actualequimolarpoolofselectedownandothersourcealiquots',S.POOL,((x,R.TEMPLATE),(oa,R.TEMPLATE)),(lib,))
    run_source = 'Published PMC11098753 Methods, DPC-seq, line 319'
    instrument = g.input('novaseq', 'Illumina NovaSeq', K.CONDITION, source=run_source)
    submitted = g.product('submitted_pool', 'Pooled DPC-seq libraries at NovaSeq submission',
                          K.LIBRARY, state=lib.state)
    g.react('submit_pool', 'Submit the equimolar pool for paired-end sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_pool', submitted.id), run_source)
    g.declare_reviewed_scope((
        'cells', 'formaldehyde', 'induce', 'pbs_wash_condition', 'pbs_wash', 'lysis_condition',
        'lysis', 'sonication_condition', 'sonicate', 'dilution', 'dilute', 'input_split',
        'genejet_condition', 'input_extract', 'precipitate_condition', 'precipitate',
        'soluble_rnase_enzyme', 'soluble_rnase_condition', 'soluble_rnase', 'soluble_qc',
        'wash1_condition', 'wash1', 'wash2_condition', 'wash2', 'wash3_condition', 'wash3',
        'proteinase_k', 'proteinase', 'bsa_stock', 'bsa', 'cold_spin_condition', 'post_pk_spin',
        'rnase_a', 'rnase', 'qubit', 'library_dna', 'glycogen1', 'ethanol1', 'precipitate_dna1',
        'ethanol1_clean_condition', 'ethanol1_clean', 'sybr_gold', 'gel_condition', 'gel_stain',
        'gel_band', 'gel_extraction_buffer', 'gel_elute', 'spinx_condition', 'spinx', 'glycogen2',
        'ethanol2', 'precipitate_dna2', 'ethanol2_clean_condition', 'ethanol2_clean',
    ), run_source + '; the study states the native fractionation and preparation of the DPC-derived DNA.')
    g.declare_reviewed_scope((
        'kit_end_prep_mix', 'kit_end_prep', 'kit_adapter', 'kit_ligase', 'kit_adapter_ligation',
        'kit_pre_pcr_recovery', 'kit_pre_pcr', 'kit_pcr_preparation', 'pcr_components',
        'kit_primer_supply', 'pcr_primer_components', 'pcr', 'kit_postprocessing', 'kit_complete',
        'kit_user', 'kit_user_enzyme',
    ), run_source + ' specifies E7645L, adapter dilution and seven PCR cycles. '
       + E7645 + ' supplies the regional kit comparison. The actual adapter and '
       'primer stocks, USER applicability and workup choices remain open.')
    g.declare_reviewed_scope((
        'final_qc', 'final_qubit_instrument', 'final_qubit', 'final_tapestation_instrument',
        'final_tapestation', 'normalized_aliquot', 'other_library_stocks', 'other_library_aliquots', 'pool',
    ), run_source + '; Qubit and TapeStation assess separate aliquots before equimolar pooling.')
    g.annotate(SourceDiscrepancy(
        'submit_pool', 'Instrument fields for the matched DPC-seq libraries',
        (SourceClaim('Published DPC-seq Methods and ArrayExpress P-MTAB-139257',
                     'The reported acquisition is paired 50-cycle Illumina NovaSeq.'),
         SourceClaim('Original SRA XML for ERR12706034, ERR12706035 and ERR12706036',
                     'All three matched DPC runs are recorded as NextSeq 500.')),
        'Keep the paper’s recipe and the archive platform attribution separately.',
        'The SDRF and SRA design identify immediate wild-type RPE-1 collection for these runs.',
        'The acquisition mask, deposited-read processing and index cycles remain open.',
    ))
    g.sequence(submitted, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 50, 'Read 2': 50},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The published Methods report paired 50-cycle NovaSeq acquisition. '
                   'The matched wild-type RPE-1 immediate-collection replicates '
                   'report NextSeq 500 in the deposited records and have variable '
                   'mate lengths. The NEBNext oligo set (single or dual index) and the '
                   'index cycles are not reported.',
    ))
    g.add_source_item(SourceItem(
        'pending', 'Native adapter stock, USER use and amplification contacts',
        'Protocol Exchange v1 identifies E7645L and its no-size-selection continuation. '
        'The separately ordered adapter, USER applicability to the occupied adapter, '
        'ligation and PCR primer contacts, and run mask remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'pcr',
        'Reviewed 2026-12-21: PMC11098753 Methods line 319 (E7645L, 1/10 adaptor dilution, seven '
        'PCR cycles, NovaSeq PE50), ArrayExpress E-MTAB-12912 IDF/SDRF and the author-posted '
        'Protocol Exchange v1 already in the review. The 1/10 dilution is the E7645 setting for the '
        'NEBNext hairpin adaptor, which requires USER opening; under the 2026-12-20 rule for '
        'standard vendor chemistry the hairpin adaptor, USER opening, NEBNext Universal/Index '
        'primers and standard Illumina sequencing primers are drawn as inferred. The oligo set '
        'and index members are not reported; a dual-index set would add an i5 window.'))
    return g

PAGE_FILE = 'dpc-seq-endogenous-crosslinks.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info, table
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    title = 'DPC-seq endogenous crosslinks'
    full_route = workflow_from_protocol_graph(graph, 'submitted_pool', stop_steps={'ethanol2_clean'})
    route = Workflow(full_route.initial, track_graph=False)
    for material, caption in (
        ('kit_end_prep_product', 'INFERRED — end repair and add 3′ dA to the gel-selected DNA'),
        ('kit_adapter_ligation_product', 'INFERRED — the NEBNext hairpin adaptor joins both ends'),
        ('kit_user_product', 'INFERRED — USER opens both hairpin loops'),
        ('pcr_product', 'INFERRED — PCR adds P5, P7 and the i7 index'),
    ):
        route.react(caption, graph.materials[material].state.rows())
    return assemble_page(graph, (
        head(title),
        '<div class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        info('DPC-seq recovers DNA that stays crosslinked to protein through KCl–SDS '
             'precipitation, releases it with proteinase K and sequences it; read coverage '
             'reports where DNA–protein crosslinks were. '
             '<a href="#sequencing-readout">Sequencing readout</a>.'),
        AnnotationSlot.INTRO,
        '<h2>From the recovered DPC DNA to the sequencing library</h2>',
        '<p>The route begins with DNA recovered from the 400–1,000 bp gel interval '
        'of the pooled technical DPC fractions from formaldehyde-treated wild-type RPE-1 cells.</p>',
        workflow_panel(route),
        info('INFERRED — the Methods name the NEBNext Ultra II kit (E7645L) with a 1/10 adaptor '
             'dilution and seven PCR cycles. The standard NEBNext hairpin adaptor, USER opening '
             'and NEBNext Universal and Index primers are drawn from vendor sequences. The '
             'oligo set is not reported; a dual-index set would add an i5 window between P5 '
             'and Read 1.'),
        '<details><summary>Full retained DPC-fraction preparation</summary>',
        f'<p><a href="{PROTOCOL_EXCHANGE}">Author-posted Protocol Exchange v1</a></p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_pool')),
        '</details>',
        SequencingReadout(
            'submitted_pool',
            note='Read 1 and Read 2 map the two ends of each recovered DPC-enriched fragment; '
                 'genomic coverage indicates crosslink enrichment. The Methods report paired '
                 '50-cycle NovaSeq acquisition; index cycles are not reported.',
            caption='INFERRED — NEBNext-indexed DPC-seq library and read directions'),
        '<details><summary>Archived runs and instrument records</summary>',
        '<p>The three matched no-recovery wild-type RPE-1 archives name NextSeq 500 and '
        'report variable mate lengths near 50 bases.</p>',
        table(('Archived run', 'Matched library', 'Read 1 mean ± SD', 'Read 2 mean ± SD'),
              [(f'<a href="https://www.ebi.ac.uk/ena/browser/view/{run}">{run}</a>',
                sample, read1, read2) for run, sample, read1, read2 in DPC_RUNS]),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_dpc-seq-endogenous.html">Research notes and source checklist</a></p>',
        '</div>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Inputcontrolisrealextractedmaterial',g.terminals['input_dna'].disposition,Disposition.UNRESOLVED)
    c('Solublequantificationdoesnotconsumeentirestock',g.terminals['soluble_remainder'].disposition,Disposition.UNRESOLVED)
    c('Threeactualreprecipitationwashes',[g.steps['wash'+str(i)].inputs[0].material for i in(1,2,3)],['dpc_pellet','wash1_kept','wash2_kept'])
    c('BSAaddedafterProteinaseK',g.steps['bsa'].inputs[0].material,'proteinase_product')
    c('CollectedDPCDNAsupernatantbeforeRNase',g.steps['rnase'].inputs[0].material,'released_supernatant')
    c('Technical pool combines retained and separately prepared DPC contributions',
      tuple(port.material for port in g.steps['pool_technical_dpc'].inputs),
      ('qubit_kept', 'other_technical_contributions'))
    c('The 50-ng aliquot is drawn from the DPC pool before precipitation',
      (g.steps['library_dna'].inputs[0].material, g.steps['precipitate_dna1'].inputs[0].material),
      ('technical_dpc_pool', 'library_dna_used'))
    c('Firstglycogencarriercontributesmolecularmaterial',[(p.material,p.role)for p in g.steps['precipitate_dna1'].inputs if p.material=='glycogen1'],[('glycogen1',R.STRUCTURAL)])
    c('SYBRGoldcontributesmolecularmaterial',[(p.material,p.role)for p in g.steps['gel_stain'].inputs if p.material=='sybr_gold'],[('sybr_gold',R.STRUCTURAL)])
    c('SpinXgelresidualexplicit',g.terminals['spinx_residual'].disposition,Disposition.UNRESOLVED)
    c('PCRconsumesproducedsame-stockcomponents',
      [p.material for p in g.steps['pcr'].inputs if p.role in {R.NUCLEOTIDES, R.STRUCTURAL}],
      ['kit_nucleotides','kit_forward','kit_reverse'])
    c('Analytical measurements guide selection of the production aliquot',
      tuple(port.material for port in g.steps['normalized_aliquot'].inputs
            if port.role is R.CONDITION),
      ('final_qubit_observation', 'final_tapestation_observation'))
    c('Poolusesnormalizedownaliquot',g.steps['pool'].inputs[0].material,'normalized_aliquot_used')
    c('Poolusesexplicitotheraliquots',g.steps['pool'].inputs[1].material,'other_normalized_aliquots')
    c('Untransferredownlibraryisretainedasremainder',g.terminals['normalized_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    c('Sourceinitialfragmentationonly',sum(s.kind==S.FRAGMENTATION for s in g.steps.values()),1)
    c('Diluted adapter enters the ligation, not the subsequent recovery',
      [step.id for step in g.steps.values()
       if any(port.material == 'kit_adapter' for port in step.inputs)], ['kit_adapter_ligation'])
    c('Publishable graph',g.publication_problems(),[])
    c('USER opening precedes the pre-PCR cleanup',g.steps['kit_pre_pcr'].inputs[0].material,'kit_user_product')
    c('Read 1 starts in the DPC insert',sp.locate(FINAL_LIBRARY,sp.TRUSEQ['R1']).reads[:2],'NN')
    c('Page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
