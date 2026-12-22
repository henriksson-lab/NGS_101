"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene,Segment,revcomp,feature
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from seqprimers import TRUSEQ
from protocol_model import molecule, role
from illumina import NEBNEXT_HAIRPIN_MODEL, NEBNEXT_USER_OPENED, NEBNEXT_UNIVERSAL_PRIMER, P5,P7,TRUSEQ_READ1,TRUSEQ_READ2

PNCTR_DEPOSITS = tuple(
    DepositedReadLayout(f'ERR{run}', (('Read 1', 75),),
        f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={experiment}&rettype=full&retmode=xml')
    for experiment, first in (('ERX5445999', 5731392), ('ERX5446000', 5731396))
    for run in range(first, first + 4)
)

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
    def clean(self,key,label,*,state=None,source=None):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w),source=source);self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.QC if qc else K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def pcr(self,key,label,forward,reverse,**kw):
        # Source one bulk preparation: produced components are copresent, not physical fractions.
        chemicals=kw.pop('primer_chemicals',{})
        stock=self.g.input(key+'_stock','Actual source prepared PCR reagent stock; quantitative internal recipe specified in step, components same tube',K.MOLECULAR)
        specs=[('f',K.OLIGO,forward,R.STRUCTURAL),('r',K.OLIGO,reverse,R.STRUCTURAL),('enzyme',K.CATALYST,None,R.CATALYST),('nt',K.MOLECULAR,None,R.STRUCTURAL),('buffer',K.CONDITION,None,R.CONDITION)]
        out=[];ins=[]
        for suffix,kind,state,role in specs:
            z=self.g.product(key+'_'+suffix,'Same prepared PCR stock '+suffix,kind,state=state,chemical_state=chemicals.get(suffix));out.append(z);ins.append((z,role))
        self.g.react(key+'_components','Copresent components of ONE source PCR stock, not extra additions',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False)
        return self.op(key,label,S.PCR,ins,geometry=PCRGeometry.unavailable(unknown_scene(),reason='Whole occupied primer landing and heterogeneous amplicon products unassembled; source exact primers retained where assigned.'),**kw)
    def finish(self, key, label, plan, *, instrument, source):
        library = self.g.product(key, label, K.LIBRARY, state=self.x.state)
        self.g.react(key + '_load', label, S.GENERIC,
                     ((self.x, R.TEMPLATE), (instrument, R.CONDITION)),
                     (library,), changes_molecule=False, source=source)
        self.g.sequence(library, plan)
        return library

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('whole source preparation unassembled','[unassembled]',placeholder=True)]);return s

def oligo(seq,name='whole source oligo',mod5=None,mod3=None):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

PROBE='GA'*10
SOURCE_OLIGO_EXCEPTIONS={'dig_probe':'Published main writes the whole probe as (GA)10 with /3Dig_N/, rather than a continuous20base string. The local source fixture independently extracts the printed repeat count and verifies expansion plus terminalDIG; no base repair or source-absence claim.'}
AUTHORITY='PublishedElsevier-sponsoredPMC8791277Methods606–632 pluspublishedTableS1mmc2PNCTR(NR)sourcecontext. Selectedmain-explicitPNCTRrepeatprobeRNAseqbranch, notMS ornewercompanionrecipe.'
def probe_scene():return oligo(PROBE,mod3='DIG')
def local_repeat_pair():
    s=Scene();s.strand('probe',[Segment('sourceGA10probe',PROBE)],mod3='DIG')
    s.anneal('rna',[Segment('conditionalRNArepeatwindow','UC'*10,inferred=True,note='Conditional20ntwindowclasswithinlargerPNCTRUCnrepeat; fullRNAregister/occupancyunassembled')],to='probe',pair=('conditionalRNArepeatwindow','sourceGA10probe'));return s

KIT_REFERENCE = "NEBNext Ultra II Directional RNA E7760/E7765 manual, revision 4.0 (April 2021), overview and §§4.1–4.9"
OLIGO_REFERENCE = "NEBNext Multiplex Oligos E7335 manual, Version 8.0_6/24, p. 5"


def kit_precursor_states():
    """Conditional cDNA precursor from the dated, named kit's depleted-RNA workflow."""
    insert = Segment("cDNA insert, sequence and length variable", "NNN...NNN",
                     placeholder=True, inferred=True)
    first = Scene()
    first.strand("dna", [insert], label="first-strand cDNA")
    first.anneal("rna", [Segment("RNA template", insert.top, placeholder=True, inferred=True)],
                 to="dna", pair=("RNA template", insert.name), label="RNA template")
    second = Scene.duplex([insert])
    second.strands["top"].label = "first-strand DNA"
    second.strands["bottom"].label = "opposite DNA synthesized with dUTP"
    prep = EndPreparedDuplex(Construct([insert]), five_prime_phosphate=False,
                            three_prime_overhang="A", overhang_inferred=True)
    tailed = dA_tailed_scene(prep)
    tailed.strands["top"].label = "first-strand DNA with 3′ dA"
    tailed.strands["bottom"].label = "dUTP-marked second strand with 3′ dA"
    return first, second, tailed


def kit_ligation_views(tailed):
    """Local contacts for one separately sold oligo option in the kit reference."""
    insert, dA = tailed.strands["top"].segs
    hairpin = NEBNEXT_HAIRPIN_MODEL
    dT = Segment("adapter 3′ dT", hairpin.overhang_3, inferred=True)
    stem = Segment("adapter stem at its 3′ arm", hairpin.right_stem, inferred=True)
    contact = Scene()
    contact.strand("cDNA", [insert, dA])
    contact.anneal("E7335 adapter end", [stem, dT], to="cDNA",
                   pair=(dT.name, dA.name))
    contact.overhang("cDNA", dA.name, polarity="3-prime", owner="substrate")
    contact.overhang("E7335 adapter end", dT.name, polarity="3-prime")

    product = Construct([stem, dT, insert, dA,
                         Segment("adapter stem at its 5′ arm", hairpin.left_stem, inferred=True)])
    joined = ligation_product_scene(product, insert.name, dA.name,
                                   label="Conditional sealed cDNA junctions; distal loops omitted")
    return contact, joined


I7_PRIMER = Construct((
    Segment("P7", P7, inferred=True),
    Segment("i7 sample index", "NNNNNN", placeholder=True, inferred=True,
            feature=feature("hypro.i7_index", "sample_index", "unknown"),
            note="Barcoded NEBNext primer member unassigned; 6 or 8 bases by oligo set"),
    Segment("i7 adapter-binding region", TRUSEQ_READ2, inferred=True),
), name="INFERRED — NEBNext barcoded i7 primer")
UNIVERSAL_PRIMER = Construct([Segment("E7335 universal PCR primer", NEBNEXT_UNIVERSAL_PRIMER,
                                      inferred=True)], name="NEBNext Universal PCR primer")


def kit_pcr_copy_reference(tailed):
    """Check an i7-side first-copy contact for the conditional E7335 adapter."""
    insert, dA = tailed.strands["top"].segs
    left = Segment("Opened adapter arm at the opposite end",
                   NEBNEXT_USER_OPENED.right_arm, inferred=True)
    right = Segment("Opened adapter arm that binds i7",
                    NEBNEXT_USER_OPENED.left_arm, inferred=True)
    precursor = Construct((left, insert, dA, right),
                          name="Conditional USER-opened cDNA strand")
    primer = I7_PRIMER
    return PrimerExtension(
        precursor, primer, len(dA.top + right.top),
        "The E7335 i7-side primer region pairs across the opened adapter arm "
        "and the retained insert dA. Two bases of its read-side region extend "
        "past the shortened adapter arm. The study's historical oligo set is unassigned.",
        template_mod3="phosphate")


def extend_kit_reference(b, tailed):
    """Continue the named current-kit route without assigning the study oligo set."""
    limit = ("Conditional 2025 kit workflow. The 2021 adapter stock, exact adapter "
             "ends, ligation junctions and primer contacts remain unassigned.")
    contact, joined = kit_ligation_views(tailed)
    recipient, donor = contact.overhangs
    adapter = b.stock("kit_adapter", "Conditional E7335 option for the separately supplied NEBNext adapter",
                      K.OLIGO, source=OLIGO_REFERENCE, inferred=True)
    b.op("kit_ligate", "INFERRED kit reference — ligate adapters to end-prepared cDNA",
         S.LIGATION, (adapter,
                     b.cat("kit_ligase", "NEBNext Ultra II Ligation Master Mix"),
                     b.stock("kit_ligation_enhancer", "NEBNext Ligation Enhancer")),
         product="Conditional adapter-ligated cDNA with E7335 junction windows", state=joined,
         geometry=AdapterLigationGeometry.known(
             "cohesive", tailed, contact, contact_pairs=((donor, recipient),),
             statement="The E7335 reference 3′ dT pairs with cDNA 3′ dA. The historical "
                       "HyPro-seq adapter stock and exact occupied junctions remain unresolved."),
         source=f"{KIT_REFERENCE}; {OLIGO_REFERENCE}")
    reference = kit_pcr_copy_reference(tailed)
    opened = molecule("Selected strand from the conditional USER-opened cDNA",
                      tuple(reference.template))
    opened.strands["molecule"].mod5 = "phosphate"
    opened.strands["molecule"].mod3 = reference.template_mod3
    b.op("kit_user", "INFERRED kit reference — treat ligated cDNA with USER",
         S.DIGESTION, (b.cat("kit_user_enzyme", "NEBNext USER Enzyme"),),
         product="Conditional USER-treated ligation product", state=opened,
         source=KIT_REFERENCE)
    b.clean("kit_ligation_cleanup", "INFERRED kit reference — recover ligated cDNA on beads",
            state=opened, source=KIT_REFERENCE)
    universal = UNIVERSAL_PRIMER
    second = PrimerExtension(reference.product(), universal, len(TRUSEQ_READ1),
                             "The E7335 universal primer binds the copied opposite arm.")
    daughter = Scene.duplex(tuple(second.product()),
                            label="INFERRED — reference daughter duplex through both PCR contacts")
    pcr_source = f"{KIT_REFERENCE}; §4.8.1A and {OLIGO_REFERENCE}, separate-primer reference"
    stock = b.g.input("kit_q5_stock", "NEBNext Ultra II Q5 Master Mix aliquot",
                      K.MOLECULAR, source=pcr_source, inferred=True)
    enzyme = b.g.product("kit_pcr_enzyme", "Q5 polymerase contribution", K.CATALYST, inferred=True)
    nucleotides = b.g.product("kit_pcr_nts", "Nucleotides from the same Q5 aliquot",
                              K.MOLECULAR, inferred=True)
    buffer = b.g.product("kit_pcr_buffer", "Buffer from the same Q5 aliquot",
                         K.CONDITION, inferred=True)
    b.g.react("kit_q5_components", "INFERRED kit reference — identify co-present Q5 mix roles",
              S.GENERIC, ((stock, R.TEMPLATE),), (enzyme, nucleotides, buffer),
              changes_molecule=False, source=pcr_source)
    b.op("library_construct", "INFERRED kit reference — amplify with barcoded primers",
         S.PCR,
         ((b.g.input("kit_pcr_forward", "NEBNext barcoded i7 primer", K.OLIGO,
                  source=pcr_source, inferred=True, chemical_state=I7_PRIMER,
                  state=molecule(I7_PRIMER.name, tuple(I7_PRIMER))), R.STRUCTURAL),
          (b.g.input("kit_pcr_reverse", "NEBNext Universal PCR primer", K.OLIGO,
                  source=pcr_source, inferred=True, chemical_state=universal,
                  state=molecule(universal.name, tuple(universal))), R.STRUCTURAL),
          (enzyme, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION)),
         product="INFERRED barcoded stranded RNA library and reaction companions",
         state=daughter,
         geometry=StrandPCRGeometry(b.x.state, (PCRStrandContact(
             "molecule", "kit_pcr_forward", I7_PRIMER, reference.anneal_nt),),
             "INFERRED — the barcoded i7 primer pairs across the opened adapter arm and the "
             "insert dA. The Universal primer pairs with the copied opposite arm of the first copy."),
         source=pcr_source)
    b.clean("kit_pcr_cleanup", "INFERRED kit reference — recover amplified library on beads",
            state=daughter, source=KIT_REFERENCE)

    b.g.declare_reviewed_scope(
        ("kit_pcr_forward", "kit_pcr_reverse", "kit_q5_stock", "kit_q5_components", "library_construct",
         "kit_pcr_cleanup_condition", "kit_pcr_cleanup"),
        f"{KIT_REFERENCE}; {OLIGO_REFERENCE}; conditional kit reference only")


def protocol_graph():
    b=B('HyPro-seq selectedPNCTRrepeatRNA proximity preparation',AUTHORITY,'Sourcecellsin10cmdish; upstreamculture/geneticconditionsoutsidegraph',K.BIOLOGICAL);g=b.g
    b.op('dsp_fix','Source.5mgmlDSP/PBS30minRT',S.CROSS_LINKING,(b.stock('dsp','ActualsourceDSPcrosslinkermolecularstock'),b.cond('dsp_conditions','SourcePBS30minRT')))
    b.clean('fix_wash','Source3xPBS+20mMTris8/5mineach')
    b.op('permeabilize','Source70percentethanolRT1h',S.PERMEABILIZATION,(b.cond('ethanol','Source70percentethanol1hRT'),))
    b.op('equilibrate','Source2xSSC/10percentformamide5min',S.GENERIC,(b.cond('equil_buffer','ActualsourceSSC/formamide'),))
    probe=g.input('dig_probe','Source50nM(GA)10/3Dig_N_PNCTRrepeatprobe',K.OLIGO,state=probe_scene(),chemical_state={'source_ordering':'(GA)10/3Dig_N/','three_prime':'sourceDIGnon-nucleotideconjugate','purpose':'RNAhybridizationtargeting, notbarcodeUMI'})
    b.op('hybridize','SourceDIGprobehybridize37Covernight',S.HYBRIDIZATION,((probe,R.STRUCTURAL),b.cond('hyb_conditions','Source2xSSC/10percentformamide/10percentdextransulfate; fulloccupiedRNAtargetunassembled')))
    b.clean('hyb_wash','Source2xSSC10percentformamide37C30min/1xSSC15minRT')
    b.op('block','Source.8percentBSA/4xSSC/100UmlRNaseinhibitor30minRT',S.GENERIC,(b.stock('block_bsa','Actual.8percentBSAmolecularcarrier'),b.stock('block_inhib','ActualmurineRNaseinhibitorprotein'),b.cond('block_buffer','Source4xSSC30minRT')))
    b.op('hypro_bind','Source2.7ugmlHyProAPEX2-DIG10.3binding1hRT',S.BINDING,(b.stock('hypro','ActualpurifiedHyProfusionproteinstock, expression/purificationfactoryunassembled'),b.stock('bind_bsa','Actual.8percentBSAcomponent of freshHyProblockingbuffer'),b.cond('hypro_conditions','Source4xSSC/1hRT')))
    b.clean('hypro_wash','Source4xSSC/4xSSC.1percentTriton/4xSSC10mineach thenPBS5min; retainsprobe-associatedpreparation')
    b.op('label','Sourceequalvolume1mMbiotinphenol/.2mMH2O2addedsolution;1minRT',inputs=(b.stock('biotin_phenol','Actualsourcebiotinphenolmolecularsubstrate, addedsolution1mM notassertedfinalconcentration'),b.stock('peroxide','Actualsourcehydrogenperoxidemolecularsubstrate, addedsolution.2mM'),b.cond('label_conditions','SourceequalvolumePBSaddition/gentleagitation1min; originalretainedHyProenzyme, nofreshaddition')),
         product='Sourceproximitylabeled/unreactedRNA/protein/othermolecularclasses; noexactradius/RNAspecificity/labelingyieldclaim')
    b.op('quench','Source3quickrinses5mMTrolox/10mMsodiumascorbatePBS',S.QUENCHING,(b.stock('trolox','Actual5mMTroloxquencher'),b.stock('ascorbate','Actual10mMsodiumascorbatequencher'),b.cond('quench_rinses','Source3rinsesinPBS')))
    b.op('rna_lysis','SourcehighSDSRIPA1mlper10cmdish/ice10minscrape/ice10min',S.EXTRACTION,(b.stock('rna_lysis_inhib','Actual100UmlmurineRNaseinhibitor'),b.cond('rna_lysis_buffer','Source150mMNaCl/1mMEDTA/50mMTris8/1percentNP40/.5percentdeoxycholate/.5percentSDS/10mMascorbate/5mMTrolox/50mMDTT')))
    b.op('sonicate','SourceBioruptor5–10cycles30sON/OFFHIGHonice',S.FRAGMENTATION,(b.cond('sonicate_program','ActualsourceRNAbranchsonication'),))
    b.op('reverse_dsp','Source37C30mincrosslinkreversal',S.THERMAL_TREATMENT,(b.cond('reverse_conditions','Actual37C30min, sourceDTTalreadyinlysisbuffer'),))
    b.op('pre_capture_pk','Source400ugPK50C1hBEFOREtotalRNAextraction/capture',S.DEPROTEINIZATION,(b.cat('pk400','Actual400ugProteinaseK'),b.cond('pk_pre_program','Source50C1h')))
    b.clean('total_rna','Source3volTRIzolLS/chloroform; retainRNAaqueousphase/PureLinkminiprep')
    b.aliquot('rna_capture_input','Source150ulRNAaliquot equal to150ulC1suspension; actualmassunassigned','Actual150ulRNAcapturealiquot','UntransferredpurifiedtotalRNAstock')
    bound=g.product('rna_bound','SourceC1-retainedRNApreparation, free/offtarget/carryoverclassesunassigned',K.MOLECULAR);flow=g.product('rna_flow','ActualRNAcapturenonretainedfraction',K.MOLECULAR)
    beads=g.input('c1','ActualpreparedC1stock150ulsuspension; beads10ulper20ugRNA scaling, sourcewashfactoryunassembled',K.SELECTION,chemical_state={'source_scale':'10ulbeadsper20ugRNA','source_bead_preparation':'B&W3x/NaOHNaCl/NaOHNaClTween/NaCl/NaClTrisEDTATween washes','actual_RNA_mass':'unassigned'})
    g.react('rna_capture','Sourceequal150ulRNA+C1suspension4C2hrotation',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(beads,R.SELECTION),b.cond('capture_buffer','Source100mMNaCl/10mMTris7.5/1mMEDTA/.2percentTween')),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'NonretainedRNAfractionnotimplicitlysequenced.'));b.x=bound
    b.clean('rna_bead_wash','SourceB&Wbufferthreewashes')
    b.op('onbead_pk','Source100ulRNAbeadreleasebuffer/.80ugulPK50C45min',S.DEPROTEINIZATION,(b.cat('pk80','Actualsource.80ugulPKin100ulbuffer'),b.cond('rna_release_buffer','Source100mMNaCl/50mMTris7.5/1mMEDTA/1percentSDS')))
    b.clean('captured_rna_extract','Source300ulTRIzolLS+80ulchloroform/aqueousRNA/ZymoRNAcleanconcentratorR1015')
    b.op('deplete','SourceNEBNextE6350maturerRNAdepletion',inputs=(b.stock('depletion_stock','ActualhistoricalNEBNextE6350reagentinventory, wholeformulation/internalfractionsunassembled'),))
    g.declare_reviewed_scope((
        'source', 'dsp', 'dsp_conditions', 'dsp_fix', 'fix_wash_condition', 'fix_wash',
        'ethanol', 'permeabilize', 'equil_buffer', 'equilibrate', 'dig_probe', 'hyb_conditions',
        'hybridize', 'hyb_wash_condition', 'hyb_wash', 'block_bsa', 'block_inhib',
        'block_buffer', 'block', 'hypro', 'bind_bsa', 'hypro_conditions', 'hypro_bind',
        'hypro_wash_condition', 'hypro_wash', 'biotin_phenol', 'peroxide', 'label_conditions',
        'label', 'trolox', 'ascorbate', 'quench_rinses', 'quench',
    ), 'Published HyPro STAR Methods, native-cell hybridization and proximity labeling, '
       'PMC8791277 lines 612–618. Supplied stock identities only.')
    g.declare_reviewed_scope((
        'rna_lysis_inhib', 'rna_lysis_buffer', 'rna_lysis', 'sonicate_program', 'sonicate',
        'reverse_conditions', 'reverse_dsp', 'pk400', 'pk_pre_program', 'pre_capture_pk',
        'total_rna_condition', 'total_rna', 'rna_capture_input', 'c1', 'capture_buffer',
        'rna_capture', 'rna_bead_wash_condition', 'rna_bead_wash', 'pk80',
        'rna_release_buffer', 'onbead_pk', 'captured_rna_extract_condition', 'captured_rna_extract',
        'depletion_stock', 'deplete',
    ), 'Published HyPro STAR Methods, RNA extraction and sequencing, PMC8791277 lines 626–632. '
       'Published kit identities and physical handoffs are covered; internal reagent geometries remain open.')
    first, second, tailed = kit_precursor_states()
    b.op("kit_first", "INFERRED kit reference — random-prime and synthesize first-strand cDNA",
         S.REVERSE_TRANSCRIPTION,
         (b.stock("kit_random", "E7765 random-primer pool; exact members unassigned",
                  K.OLIGO, source=KIT_REFERENCE, inferred=True),
          b.cat("kit_rt", "E7765 reverse-transcription mix")),
         state=first, source=KIT_REFERENCE)
    b.op("kit_second", "INFERRED kit reference — synthesize the dUTP-marked second strand",
         S.EXTENSION,
         (b.stock("kit_dutp", "E7765 second-strand reaction buffer with dUTP mix"),
          b.cat("kit_second_enzyme", "E7765 second-strand enzyme mix")),
         state=second, source=KIT_REFERENCE)
    b.clean("kit_second_cleanup", "INFERRED kit reference — recover cDNA on beads after second-strand synthesis",
            state=second)
    b.op("kit_endprep", "INFERRED kit reference — end-repair and add opposing 3′ dA overhangs",
         S.END_REPAIR, (b.cat("kit_endprep_enzyme", "E7765 Ultra II End Prep Enzyme Mix"),),
         state=tailed, source=KIT_REFERENCE)
    extend_kit_reference(b, tailed)
    # Separate the material submitted to the kit from the molecules that enter the pool.
    quant = g.product('quant_library', 'Indexed library aliquot for quantification',
                      K.MOLECULAR, state=b.x.state)
    reserve = g.product('unquantified_library', 'Remaining indexed library',
                        K.MOLECULAR, state=b.x.state)
    g.react('quant_allocation', 'Split off the aliquot for library quantification',
            S.SPLIT, ((b.x, R.TEMPLATE),), (quant, reserve), changes_molecule=False)
    kit = g.input('quant_stock', 'NGSBIO Library Quant Kit Blue PB71.15-01', K.CONDITION)
    assessment = g.product('quant_assessment', 'Measured indexed library concentration', K.QC)
    allocation = g.product('quant_pool_constraint', 'Library concentration available for pooling',
                           K.CONDITION)
    g.react('quant_measurement', 'Quantify the separate library aliquot by kit qPCR',
            S.GENERIC, ((quant, R.ANALYTE), (kit, R.CONDITION)), (assessment, allocation),
            source='Published Methods, RNA sequencing; PCR Biosystems PB71.15 v2.1, pp. 1–2',
            changes_molecule=False,
            reason='The assay observes amplifiable library. The measured value and study-specific '
                   'pooling volumes are unassigned.')
    g.mark_terminal(Terminal(assessment.id, Disposition.QC, 'Quantification measurement.'))
    own = g.product('pool_input_selected', 'Selected indexed library contribution',
                    K.MOLECULAR, state=reserve.state)
    remainder = g.product('pool_input_remainder', 'Untransferred indexed library',
                          K.MOLECULAR, state=reserve.state)
    g.react('pool_input', 'Allocate a contribution from the indexed library',
            S.SPLIT, ((reserve, R.TEMPLATE), (allocation, R.CONDITION)),
            (own, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred stock. Amount and fate remain open.'))
    others = g.input('other_libraries', 'Other indexed library aliquots', K.MOLECULAR)
    pool = g.product('pool', 'Pooled indexed sequencing libraries', K.MOLECULAR, state=own.state)
    g.react('pool_libraries', 'Pool indexed libraries after quantification', S.POOL,
            ((own, R.TEMPLATE), (others, R.TEMPLATE), (allocation, R.CONDITION)), (pool,))
    g.declare_reviewed_scope(
        ('quant_allocation', 'quant_stock', 'quant_measurement', 'pool_input',
         'other_libraries', 'pool_libraries'),
        'Published Methods, RNA sequencing; PCR Biosystems PB71.15 Lo-ROX v2.1, pp. 1–2 '
        '(reference assay identity only)',
    )
    b.x = pool
    acquisition_source = 'Published Methods, RNA sequencing, PMC8791277 JATS line 632'
    instrument = g.input('nextseq_run', 'NextSeq 500 with NextSeq 500/550 v2.5 75-cycle kit',
                         K.CONDITION, source=acquisition_source)
    daughter = b.x.state
    b.finish('library', 'HyPro-seq RNA library pool', SequencingPlan(
        library=Construct(daughter.strands['top'].segs, name='HyPro-seq library'),
        primers=(TRUSEQ['R1'], TRUSEQ['I1']),
        acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 75},
        deposited_reads=PNCTR_DEPOSITS,
        read_uses={'Read 1': 'include'},
        limitation='The published Methods specify single-read sequencing on NextSeq 500 '
                   'using a 75-cycle kit. The matched HeLa PNCTR replicates A and B have '
                   'eight runs with one fixed 75-base deposited read each. Samples were '
                   'demultiplexed, so an i7 index read was acquired; its cycles are not reported. '
                   'Primer contacts are inferred from standard NEBNext/Illumina chemistry.',
    ), instrument=instrument, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'library_load', 'library'), acquisition_source)
    g.declare_reviewed_scope((
        'kit_random', 'kit_rt', 'kit_first', 'kit_dutp', 'kit_second_enzyme', 'kit_second',
        'kit_second_cleanup_condition', 'kit_second_cleanup', 'kit_endprep_enzyme', 'kit_endprep',
        'kit_adapter', 'kit_ligase', 'kit_ligation_enhancer', 'kit_ligate', 'kit_user_enzyme',
        'kit_user', 'kit_ligation_cleanup_condition', 'kit_ligation_cleanup',
    ), 'Published HyPro RNA sequencing names E7765. ' + KIT_REFERENCE
       + ' supplies a conditional kit comparison for the selected stages.')
    g.add_source_item(SourceItem(
        'native_hypro_library_contacts', 'Historical depletion and directional library reagents',
        'Published Methods name E6350 and E7765. The April 2021 manual supports '
        'the conditional duplex and primer relations. Exact study revisions, index stocks and '
        'native sequencing contacts remain open.'))
    g.cover_source_item(SourceCoverage(
        'native_hypro_library_contacts', 'modelled', 'library_construct',
        'Reviewed 2026-12-21: E6350 depletion and E7765 directional prep with NEBNext barcoded '
        'primers are standard vendor chemistry (rule 2026-12-20). Adapter, USER opening, i7 and '
        'Universal primer contacts and the TruSeq Read 1/i7 sites are drawn as inferred; the '
        'barcode member remains a labelled sample-index placeholder.'))
    return g


def infusion_control_graph():
    b = B('HyPro infusion control', AUTHORITY,
          'Separate fixed and permeabilized cell preparation for the published control', K.BIOLOGICAL)
    b.op('infusion_control','Sourcecontrol5.4ugmlHyProinPBS5minthenproximitylabeling',inputs=(b.stock('infusion_hypro','Actualseparate5.4ugmlHyProfusioncontrolstock'),b.stock('infusion_bp','Actualcontrolbiotinphenoladdedsolution1mM'),b.stock('infusion_h2o2','Actualcontrolperoxideaddedsolution.2mM'),b.cond('infusion_program','Source5minPBSinfusionthen1minbiotinylation; controlallocation/quenchandRNAseqworkupnotinstantiated')))
    b.g.mark_terminal(Terminal(b.x.id, Disposition.UNRESOLVED,
                              'Downstream control RNA library preparation is outside this view.'))
    b.g.declare_reviewed_scope(
        ('source', 'infusion_hypro', 'infusion_bp', 'infusion_h2o2', 'infusion_program',
         'infusion_control'),
        'Published HyPro STAR Methods, infusion control.',
    )
    return b.g

PAGE_FILE = "hypro-seq.html"


def render_page():
    from chemdraw import protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph()
    graph.require_publishable()
    plan = graph.sequencing['library']
    return "\n".join((
        head("HyPro-seq RNA library preparation"),
        '<main class="wrap" data-protocol-complete="true"><h1>HyPro-seq RNA library preparation</h1>',
        '<p><a href="01_hypro-seq.html">Research notes</a></p>',
        info("The workflow starts with the biotinylated RNA recovered from HyPro labelling. "
             "INFERRED — the NEBNext E7765 directional route, adapter and barcoded primers are "
             "drawn from NEB and Illumina documents; the study names only the kits. "
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>Make stranded cDNA and recover the indexed library</h2>',
        protocol_graph_panels(graph, first_view=(
            ('kit_second_product', 'deplete_product'),
            ('kit_pcr_cleanup_kept', 'kit_ligation_cleanup_kept'),
        )),
        '<details><summary>Independent HyPro infusion control</summary>',
        workflow_panel(workflow_from_protocol_graph(infusion_control_graph(),
                                                    'infusion_control_product'), reference=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        diagram(plan.library, plan.primers,
                caption='INFERRED — indexed NEBNext library with TruSeq Read 1 and i7 index sites'),
        read_spec_table((read_spec('Read 1', 75, 'Stranded transcript-derived sequence for comparing '
                                   'RNA enrichment around PNCTR with the separate control', 'include'),
                         read_spec('Index 1 (i7)', None, 'Sample barcode for demultiplexing',
                                   'demultiplex')),
                        plan.limitation),
        '</section></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();local_repeat_pair()
    c('Probeiswhole20ntrepeat',PROBE,'GAGAGAGAGAGAGAGAGAGA')
    c('PKbeforecaptureactualorder',g.steps['total_rna'].inputs[0].material,'pre_capture_pk_product')
    c('NoMSproteinbeadamountsubstitution',g.materials['c1'].chemical_state['source_scale'],'10ulbeadsper20ugRNA')
    c('OnbeadPKusesactualwashedC1preparation',g.steps['onbead_pk'].inputs[0].material,'rna_bead_wash_kept')
    c('Actual other indexed library contribution',
      tuple(x.material for x in g.steps['pool_libraries'].inputs),
      ('pool_input_selected', 'other_libraries', 'quant_pool_constraint'))
    control = infusion_control_graph()
    c('Control stock has an independent preparation and terminal',
      ('infusion_control_product' in g.materials,
       control.terminals['infusion_control_product'].disposition),
      (False, Disposition.UNRESOLVED))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2021.10.009_PMC8791277.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2021.10.009')):
        import re
        t=p.read_text();n=''.join(t.split()).replace('µ','μ');m=re.search(r'The\s+\(GA\)([0-9]+)\s+DNA oligonucleotide probe.*?/3Dig_N/',t,re.S);c('Originalwholemodifiedrepeatdescriptor',m is not None,True)
        if m:c('Wholeoligoexpansionfromoriginalrepeatcount',PROBE,'GA'*int(m.group(1)))
        c('Wholemodifiedsourceprobeclass','(GA)10' in t and '/3Dig_N/'in t,True)
        c('Sourceequalvolumeaddedsolution','equalvolumeof1×PBScontaining1mMbiotin-phenol' in n,True)
        c('RNAcapturesecondPKdose','0.80μg/μlproteinaseK'in n,True)
    c('Publishable graph',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
