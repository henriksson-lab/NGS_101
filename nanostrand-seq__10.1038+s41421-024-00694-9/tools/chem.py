"""Source-owned private partial NanoStrand preparation; geometry remains unassembled."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from nextera import ME_RC,ADAPTOR_S5
from illumina import TRUSEQ_READ1
TITLE='NanoStrand-seq selected GM12878 route'
AUTHORITY='Published PMC11231365 main76/172–194; publishedSI FigS1caption and wholeTableS1workbook context inspected,3originals. SQK-LSK109 Rev. AJ molecular finishing comparison; exact PromethION implementation unassigned.'
INITIAL='Source GM12878 cultured cells for RO3306 synchronization and24hBrdU exposure; mouse concentrations separate'
CELL_INPUT=True
READOUT = ('The Methods name PromethION 48, R9.4.1 and SQK-LSK109. BioProject PRJNA961850 '
           'lists SRR27447640 as a single-read PromethION run for GM12878. The SRA record '
           'reports one read per spot and a deposited mean of 2,251 bases for that run. '
           'The archived experiment identifies sc0333. Its correspondence to the displayed '
           'workbook cell remains open.')
DEFERRED='The historical Vazyme guide, exact PromethION SQK-LSK109 implementation and complete primer/end geometry remain open. Linked author demultiplexing files establish one named HG001 barcode pair and its 24-base sequences. The repeated published Table S1 entries, physical order membership and the linkage of this named library to SRR27447640 remain open. Main Methods specify ME with 5′ phosphate and 3′ amine; Table S1 lists only 5′ phosphate.'
BARCODE_EXAMPLE = ('20220418_S5CSTreat.sc001', 'AACTAGGCACAGCGAGTCTTGGTT',
                   'AAGAAAGTTGTCGGTGTCTTTGTG')  # Barcode.1st = Bar9; Barcode.2nd = Bar1
AMP=TRUSEQ_READ1[:24]
TAG_ARM=ADAPTOR_S5[:21]
OLIGOS={
 'Source ME short5P3NH2':{'segments':lambda:[Segment('ME reverse',ME_RC)],'mod5':'P','mod3':'NH2','chemistry':{'polymer':'DNA','five_prime':'P','three_prime':'NH2'}},
 'Source S5 long':{'segments':lambda:[Segment('S5 adapter',ADAPTOR_S5)],'chemistry':{'polymer':'DNA'}},
 'Source first strand tagging primer':{'segments':lambda:[Segment('amplification arm',AMP),Segment('first cellbarcode','N'*24,placeholder=True,feature=feature('nanostrand_first','cell_barcode','unknown')),Segment('source tagging arm',TAG_ARM)],'chemistry':{'polymer':'DNA','barcode_width':24,'barcode_code':'unassigned;TableS1apparentconflict'}},
 'Source second strand tagging primer':{'segments':lambda:[Segment('amplification arm',AMP),Segment('second cellbarcode','N'*24,placeholder=True,feature=feature('nanostrand_second','cell_barcode','unknown')),Segment('source tagging arm',TAG_ARM)],'chemistry':{'polymer':'DNA','barcode_width':24,'barcode_code':'unassigned;TableS1apparentconflict'}},
 'Source single amplification primer':{'segments':lambda:[Segment('source amplification primer',AMP)],'chemistry':{'polymer':'DNA'}}}

from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView
from chemdraw import Construct,Scene,Segment,feature,revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry

def scene(label):
    item=OLIGOS.get(label)
    if item is None:return None
    sc=Scene();sc.strand('oligo',item['segments'](),mod5=item.get('mod5',''),mod3=item.get('mod3',''));return sc

def adapter_duplex():
    duplex = Scene()
    duplex.strand('s5', [Segment('S5 extension', ADAPTOR_S5[:-len(ME_RC)]),
                         Segment('S5 mosaic end', ADAPTOR_S5[-len(ME_RC):])])
    duplex.anneal('me', OLIGOS['Source ME short5P3NH2']['segments'](), to='s5',
                  pair=('ME reverse', 'S5 mosaic end'), mod5='P', mod3='NH2')
    return duplex


def chemistry(label):return OLIGOS.get(label,{}).get('chemistry')

def amplified_reference(*, first_code=None, second_code=None):
    second_barcode = OLIGOS['Source second strand tagging primer']['segments']()[1]
    first_barcode = OLIGOS['Source first strand tagging primer']['segments']()[1]
    if first_code is not None and second_code is not None:
        first_barcode = Segment(first_barcode.name, revcomp(first_code),
                                feature=first_barcode.feature, inferred=True)
        second_barcode = Segment(second_barcode.name, second_code,
                                 feature=second_barcode.feature, inferred=True)
    return Construct([
        Segment('Second-tag amplification arm', AMP, inferred=True),
        second_barcode,
        Segment('Second-tag linker', ADAPTOR_S5, inferred=True),
        Segment('Host genomic interval', 'X' * 24, placeholder=True),
        Segment('Copied first-tag linker', revcomp(ADAPTOR_S5), inferred=True),
        first_barcode,
        Segment('Copied first-tag amplification arm', revcomp(AMP), inferred=True),
    ], name='Figure S1d amplified host-DNA reference')

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL if CELL_INPUT else K.MOLECULAR,primary=True)
    def stock(key,label):return g.input(key,label,K.OLIGO,state=scene(label),chemical_state=chemistry(label))
    def op(key,label,kind,reagent,product,oligos=(),*,state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        ins=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,o in enumerate(oligos):ins.append((stock(key+'_oligo_'+str(i),o),R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Source-specific compound transition or molecular geometry remains unassembled in this selected model.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,ins,(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physically recovered source preparation; exact recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_waste','Physically separated source workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical workup, not perfect molecular exclusion.');x=y
    def split(key,label,rest_label,disposition=Disposition.UNRESOLVED):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=x.state);r=g.product(key+'_rest',rest_label,K.QC if disposition==Disposition.QC else K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,disposition,rest_label));x=y
    def qc(key,label):split(key,'Production preparation retained after separate analytical aliquot',label,Disposition.QC)
    def external_anneal(key,primer,label,enzyme,programme,product,rt=False):
        nonlocal x
        p=stock(key+'_primer',primer);c=g.input(key+'_anneal_condition',label,K.CONDITION)
        t=g.product(key+'_template','Same-tube template component after annealing; external primer tracked separately, not an isolated fraction',K.MOLECULAR)
        retained=g.product(key+'_retained_primer','Same-tube co-retained external primer component, not a second stock addition or intramolecular geometry',K.OLIGO,state=scene(primer),chemical_state=chemistry(primer))
        g.react(key+'_anneal',label,S.THERMAL_TREATMENT,((x,R.TEMPLATE),(p,R.STRUCTURAL),(c,R.CONDITION)),(t,retained))
        e=g.input(key+'_enzyme',enzyme,K.CATALYST);y=g.product(key+'_product',product,K.MOLECULAR)
        g.react(key,programme,S.REVERSE_TRANSCRIPTION if rt else S.EXTENSION,((t,R.TEMPLATE),(retained,R.STRUCTURAL),(e,R.CATALYST)),(y,));x=y

    # Independent stock preparation; the nucleus receives one loaded-stock aliquot.
    me=stock('stock_me','Source ME short5P3NH2');s5=stock('stock_s5','Source S5 long')
    anneal_condition=g.input('stock_anneal_condition','Source oligos dissolved100uM in PCRgradewater,annealed50uM; thermal programme not assigned',K.CONDITION)
    duplex=g.product('stock_adapter_duplex','Annealed ME/S5 adapter duplex',K.ADAPTER,
                     state=adapter_duplex())
    g.react('stock_adapter_anneal','Source independent ME/S5 annealing before transposon loading',S.HYBRIDIZATION,((s5,R.TEMPLATE),(me,R.STRUCTURAL),(anneal_condition,R.CONDITION)),(duplex,))
    tn5=g.input('stock_tn5','Source10ul Vazyme TagmentEnzyme2ugul for50ul loading reaction',K.MOLECULAR)
    coupling=g.input('stock_coupling','Source7ul50uM adapter/33ulCouplingBuffer,55C10min',K.CONDITION)
    loaded=g.product('loaded_stock','Source50ul adapter-loaded Tn5 preparation; precise stoichiometry/unbound companion species unassembled',K.MOLECULAR)
    g.react('stock_load','Bind Tn5 to the prepared ME/S5 duplex',S.BINDING,
            ((duplex,R.TEMPLATE),(tn5,R.STRUCTURAL),(coupling,R.CONDITION)),(loaded,),
            source=AUTHORITY+' Methods 176; loading stoichiometry and occupancy unassigned.')
    dilution=g.input('stock_dilution_buffer','Source1:5000 stock dilution in50percentglycerol/50mMHEPESpH7.2/100mMNaCl/0.1mMEDTA/1mMDTT/0.1percentTriton;single-usealiquots/-80C',K.CONDITION)
    diluted=g.product('diluted_loaded_stock','Source diluted loaded-transposon preparation',K.MOLECULAR)
    g.react('stock_dilute','Source1:5000 dilution',S.GENERIC,((loaded,R.TEMPLATE),(dilution,R.CONDITION)),(diluted,),changes_molecule=False)
    used=g.product('loaded_stock_aliquot','Source1ul diluted loaded-transposon stock for chosen nucleus',K.MOLECULAR);rest=g.product('loaded_stock_remainder','Remaining diluted transposon stock; actual remaining volume/fate unassigned',K.MOLECULAR)
    g.react('stock_aliquot','Allocate source1ul diluted complex stock',S.SPLIT,((diluted,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Stock remainder is not silently added to the selected nucleus.'))
    bound_enzyme=g.product('loaded_tn5_component','Enzyme component of the same chosen loaded-stock aliquot; not a new Tn5 addition or physical fraction',K.CATALYST)
    bound_adapter=g.product('loaded_adapter_component','ME/S5 adapter component of that same loaded-stock aliquot; not newly added free oligos or a physical fraction',K.ADAPTER)
    g.react('loaded_stock_components','Non-transforming component representation of one loaded aliquot; companions/endgeometry remain unassembled',S.GENERIC,((used,R.TEMPLATE),),(bound_enzyme,bound_adapter),changes_molecule=False)
    op('synchronize','Source10uMRO3306 4h at50–60percentconfluency',S.GENERIC,'Source RO3306 treatment','Source synchronized cells')
    op('brdu','Source release into40uMBrdU24h',S.MAGIC,'Source in-cell nucleotide incorporation; one-cycle labeling classes unassembled','Source GM12878 BrdU-labeled daughter/other cell classes; incomplete labeling retained')
    clean('cellwash','Source twicecoldPBSwash')
    op('nuclei','Source nuclei isolation100mMTrispH7.4/150mMNaCl/1mMCa/0.5mMMg/0.1percentNP40/2percentBSA10minice',S.PERMEABILIZATION,'Source nuclei isolationbuffer','Source nuclei suspension and residual cell material')
    op('stain_nuclei', 'Stain the isolated nuclei before flow sorting', S.GENERIC,
       'Hoechst 33258 and propidium iodide, 10 µg/mL each',
       'Stained nuclear preparation before sorting')
    gate = g.input('sort_gate', 'G1 gate with reduced Hoechst signal, Supplementary Figure S1a',
                   K.SELECTION)
    chosen = g.product('chosen_nucleus_used', 'One gated nucleus sorted directly into '
                       '2.5 µL lysis buffer', K.MOLECULAR)
    other = g.product('chosen_nucleus_rest', 'Nuclei outside the selected single-cell preparation',
                      K.MOLECULAR)
    g.react('chosen_nucleus', 'Sort the selected G1 nucleus into lysis buffer', S.SELECTION,
            ((x, R.TEMPLATE), (gate, R.SELECTION)), (chosen, other))
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Other nuclei outside this route'))
    x = chosen
    op('lysis','SourceQiagenprotease1mgml/0.3percentTriton/20mMKCl/2mMTE50C3h70C30min;optional-80Cstorage',S.DEPROTEINIZATION,'Source Qiagenprotease','Source nucleus lysate with DNA/RNA/protein remnants')
    mix=g.input('tagment_condition','Source2.5ul transpositionmix:1ul5xTAPS_PEG8K/1ul chosen loadedstock/0.5ulwater;55C10min',K.CONDITION)
    tagged=g.product('tagment_product','Source singleS5-loaded tagmentation products with residual untagged DNA, protein/adapter companion species and reagents',K.MOLECULAR)
    g.react('tagment','Source tagmentation with prepared1ul diluted loaded-stock aliquot; no fresh free ME/S5 oligos',S.TAGMENTATION,((x,R.TEMPLATE),(bound_enzyme,R.CATALYST),(bound_adapter,R.STRUCTURAL),(mix,R.CONDITION)),(tagged,));x=tagged
    op('tn5_stop','Source1ul0.25percentSDS55C10min',S.QUENCHING,'Source SDS','Source dissociated/denatured transposase preparation')
    op('sds_quench','Source1.25ul20percentTween20 roomtemperature5min',S.QUENCHING,'Source Tween20','Source SDS-quenched mixture')
    op('gap','Source0.5ulBst2.0/1ul10xIsothermal/0.5ul10mMdNTP/0.75ulwater65C30min',S.EXTENSION,'Source Bst2.0 DNA polymerase','Source gap-filled blunt-end fragments; exact product states unassembled')
    clean('gap_clean','Source0.8xAMPure/elute9ulwater')
    op('uv_nick','Source1ulHoechst33258(1mgml),365nm3000Jm2',S.CHEMICAL_CONVERSION,'Source Hoechst-sensitized UVA treatment','Source BrdU-associated nicked daughter-strand preparation; not complete physical daughterDNA removal')
    op('tag1','Source13.5ulMix1,200nM firstprimer;94C2min62C5min68C10min',S.EXTENSION,'Source0.2ulTksGflex/10ul2xbuffer','Source first-strand-tagged derivative classes plus nicked labeled strands/remnants',('Source first strand tagging primer',))
    op('exo1','Source2ulExoI37C30min80C20min',S.DIGESTION,'Source ExoI','Source primer-digested firststrand mixture; remnants retained beforecleanup')
    clean('tag1_clean','Source0.8xAMPure/elute10ulwater')
    terminal = Segment('Complementary amplification arm copied from first tag', revcomp(AMP), inferred=True)
    genomic = Segment('Upstream twice-tagged DNA interval', 'X' * 24, placeholder=True)
    tagged_reference = Scene()
    tagged_reference.strand('selected tagged strand', [genomic, terminal],
                            label='INFERRED — one complete second-tag copy')
    tagged_reference.note('selected tagged strand', 'This local view assumes copying reached the first tag. '
                          'The original paired partner and opposite amplification contact remain open.')
    op('tag2','Source13.5ulMix2,200nM secondprimer;94C2min62C5min68C10min',S.EXTENSION,'Source separate0.2ulTksGflex/10ul2xbuffer','Source second-strand-tagged derivative classes; first/secondcodesdistinctinmain, valuesunassigned',('Source second strand tagging primer',), state=tagged_reference)
    op('exo2','Source2ulExoI37C30min80C20min',S.DIGESTION,'Source freshExoI addition','Source primer-digested taggedproduct mixture', state=x.state)
    clean('tag2_clean','Source0.8xAMPure/elute11ulwater', state=x.state)
    reference = amplified_reference()
    pcr_source = AUTHORITY + ' Methods 194, amplification of single-cell genomic DNA'
    primer_order = Construct([Segment('Source amplification primer', AMP)],
                             name='Source single amplification primer')
    primer = g.input('pcr_oligo_0', primer_order.name, K.OLIGO,
                     state=primer_order, source=pcr_source)
    polymerase = g.input('pcr_stock', 'Tks Gflex DNA Polymerase for library amplification',
                         K.CATALYST, source=pcr_source)
    buffer = g.input('pcr_buffer', '2× Gflex PCR buffer with Mg²⁺ and dNTPs',
                     K.CONDITION, source=pcr_source)
    initial_contact = StrandPCRGeometry(
        x.state,
        (PCRStrandContact('selected tagged strand', primer.id, primer_order, len(AMP)),),
        'INFERRED — the ordered amplification primer binds the copied first-tag arm '
        'if the second-tag extension reached it. The opposite founder site remains open.',
        symmetric_species=True)
    amplified = g.product('pcr_product', 'Representative single-primer amplicon and co-carried material',
                          K.MOLECULAR, state=Scene.duplex(list(reference), label=reference.name),
                          inferred=True, source=pcr_source)
    g.react('pcr', 'INFERRED — representative amplicon from the 21-cycle single-primer PCR',
            S.PCR, ((x, R.TEMPLATE), (primer, R.STRUCTURAL),
                    (polymerase, R.CATALYST), (buffer, R.CONDITION)),
            (amplified,), geometry=initial_contact, source=pcr_source)
    g.declare_reviewed_scope((primer.id, polymerase.id, buffer.id, 'pcr'), pcr_source)
    x = amplified
    repeat_sites = PCRGeometry.symmetric(
        reference, PCRPrimer('Source amplification primer', AMP),
        statement='Figure S1d shows the amplified molecule. Both tested sites face inward '
                  'on that product reference. Only one initial site is checked on the retained modeled strand.',
    )
    g.annotate(DetailView('pcr', 'INFERRED — one primer at both amplicon ends',
                          repeat_sites.statement, state=repeat_sites.rows()))
    clean('pcr_clean', 'Recover amplified DNA with 0.8× AMPure XP beads', state=x.state)
    aliquot = g.product('quant_aliquot', 'Analytical amplicon aliquot', K.QC, state=x.state)
    retained = g.product('quant_retained', 'Purified amplicons retained for pooling',
                         K.MOLECULAR, state=x.state)
    g.react('quant', 'Take a separate sample for Qubit quantification', S.SPLIT,
            ((x, R.TEMPLATE),), (aliquot, retained))
    qubit = g.input('quant_reagent', 'Qubit dsDNA HS assay (Q32851)', K.CONDITION)
    measured = g.product('quant_measured', 'Measured analytical aliquot', K.QC)
    estimate = g.product('quant_estimate', 'DNA quantity informing equal-amount pooling', K.CONDITION)
    g.react('quant_measure', 'Measure purified amplicon quantity', S.GENERIC,
            ((aliquot, R.TEMPLATE), (qubit, R.CONDITION)), (measured, estimate),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical aliquot.'))
    others = g.input('other_cell_amplicons', 'Other separately prepared cell amplicons with distinct barcode pairs',
                     K.MOLECULAR, primary=True)
    pool = g.product('pool_product', 'Equal-amount pool; drawing follows one barcode pair',
                     K.MOLECULAR, state=retained.state)
    g.react('pool', 'Pool purified cell amplicons in equal amounts', S.POOL,
            ((retained, R.TEMPLATE), (others, R.TEMPLATE), (estimate, R.CONDITION)), (pool,))
    g.declare_reviewed_scope(('quant', qubit.id, 'quant_measure', 'pool'),
                             AUTHORITY + ' Methods 194, amplification, quantification and pooling.')
    x = pool
    clean('long_clean1', 'First 0.7× AMPure long-fragment recovery', state=x.state)
    clean('long_clean2', 'Second 0.7× AMPure long-fragment recovery', state=x.state)
    qc('size_qc','Separate source representative Bioanalyzer sizeQC; not recoveryinto production')
    split('ont_aliquot','Source~1ug pooled amplicon input for ONT kit','Unselected pooled amplicon mass/fate unassigned')
    ont_guide = ('Oxford Nanopore SQK-LSK109 GDE_9063_v109_revAJ_14Aug2019, '
                 'DNA repair and end-prep and Adapter ligation and clean-up, pp. 6–11. '
                 'Conditional comparison from the MinION guide for this named kit. '
                 'The study-specific PromethION loading and exact adapter seals require independent evidence.')
    repair_mix = g.input('ont_repair_mix', 'Reference NEBNext FFPE DNA Repair Mix', K.CATALYST,
                         inferred=True, source=ont_guide)
    end_mix = g.input('ont_end_prep_mix', 'Reference NEBNext Ultra II End Repair/dA-Tailing Module',
                      K.CATALYST, inferred=True, source=ont_guide)
    guide_insert = Construct(x.state.strands['top'].segs,
                             name='Selected barcode-bearing amplicon carried from the pool')
    prepared_reference = dA_tailed_scene(EndPreparedDuplex(
        guide_insert, five_prime_phosphates=(None, None), overhang_inferred=True))
    end_prepared = g.product('ont_end_prepped', 'Guide-reference end preparation of the selected long pooled amplicons',
                             K.MOLECULAR, state=prepared_reference, inferred=True, source=ont_guide)
    g.react('ont_end_prep', 'INFERRED — perform same-tube repair and end preparation', S.END_REPAIR,
            ((x, R.TEMPLATE), (repair_mix, R.CATALYST), (end_mix, R.CATALYST)),
            (end_prepared,), source=ont_guide,
            reason='The study names the adaptor kit. Its precise end-prep, control addition '
                   'and choice of optional preligation bead cleanup remain open.')
    amx = Scene()
    amx.strand('AMX', [Segment('SQK-LSK109 adapter stock', '[AMX sequence and ligating termini]',
                              placeholder=True)], label='Named guide adapter stock')
    adapter = g.input('ont_amx', 'Reference SQK-LSK109 Adapter Mix (AMX)', K.ADAPTER,
                      state=amx, inferred=True, source=ont_guide)
    ligase = g.input('ont_quick_ligase', 'Reference NEBNext Quick T4 DNA Ligase from E6056',
                     K.CATALYST, inferred=True, source=ont_guide)
    buffer = g.input('ont_ligation_buffer', 'Reference SQK-LSK109 Ligation Buffer (LNB)',
                     K.CONDITION, inferred=True, source=ont_guide)
    retained_insert = Scene.duplex(list(guide_insert),
                                  label='Known insert regions of the indexed amplicon')
    retained_insert.note('top', 'The barcode-containing amplicon survives adapter ligation. '
                                'The native AMX strand, occupied end and junction remain open.')
    ligated = g.product('ont_ligated', 'Adapter-bearing amplicons and remaining ligation components',
                        K.MOLECULAR, state=retained_insert, inferred=True, source=ont_guide)
    g.react('ont_ligate', 'INFERRED — ligate the SQK-LSK109 adapters to the prepared amplicons',
            S.LIGATION, ((end_prepared, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST), (buffer, R.CONDITION)), (ligated,),
            source=ont_guide,
            geometry=AdapterLigationGeometry.unavailable(
                'The study submits the selected long pooled amplicons for SQK-LSK109 library construction. '
                'The MinION guide supplies the conditional dA-tailed precursor view. Exact PromethION '
                'study adapter contacts and any intervening preligation cleanup remain open.',
                end_prepared.state, adapter.state))
    beads = g.input('ont_recovery_beads', 'Reference AMPure XP for post-ligation recovery',
                    K.SELECTION, inferred=True, source=ont_guide)
    wash = g.input('ont_wash', 'Guide lists LFB or SFB; study choice unassigned',
                   K.CONDITION, inferred=True, source=ont_guide)
    recovered = g.product('ont_recovered', 'Adapter-bearing eluate for the loading handoff',
                          K.MOLECULAR, state=ligated.state, inferred=True, source=ont_guide)
    waste = g.product('ont_cleanup_waste', 'Separated post-ligation supernatant and wash fractions',
                      K.WASTE)
    g.react('ont_recover', 'INFERRED — recover the ligated library from the bead fraction',
            S.CLEANUP, ((ligated, R.TEMPLATE), (beads, R.SELECTION), (wash, R.CONDITION)),
            (recovered, waste), source=ont_guide)
    g.discard(waste, 'Excluded by the guide-reference bead workup.')
    g.declare_reviewed_scope(('ont_repair_mix', 'ont_end_prep_mix', 'ont_end_prep',
                              'ont_amx', 'ont_quick_ligase', 'ont_ligation_buffer', 'ont_ligate',
                              'ont_recovery_beads', 'ont_wash', 'ont_recover'), ont_guide)
    run_source = 'Published PMC11231365 Methods lines 194 and 198, Long-read library sequencing'
    device = g.input('promethion', 'PromethION 48 with R9.4.1 flow cell',
                     K.CONDITION, source=run_source)
    library = g.product('library', 'Library submitted for nanopore acquisition', K.LIBRARY,
                        state=recovered.state)
    g.react('loading', 'Submit the recovered library to the PromethION 48',
            S.GENERIC, ((recovered, R.TEMPLATE), (device, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((device.id, 'loading', library.id), run_source)
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Assign strand and cell from barcode pairs, orient non-template '
                               'reads to the template strand and remove barcode sequence.'},
        limitation=READOUT + (
        ' Published Methods and Supplementary Figure S2 place the forward second barcode '
        'and reverse first barcode at the head and tail of template reads. Non-template '
        'reads start with the forward first barcode and end with the reverse second '
        'barcode. Demultiplexing removes the barcodes and reorients non-template reads.'
    )))
    g.declare_reviewed_scope((
        'input', 'synchronize', 'synchronize_stock', 'brdu', 'brdu_stock', 'cellwash',
        'cellwash_condition', 'nuclei', 'nuclei_stock', 'stain_nuclei', 'stain_nuclei_stock',
        'sort_gate', 'chosen_nucleus', 'lysis', 'lysis_stock',
    ), 'Published PMC11231365 Methods lines 172–174 and Supplementary Figure S1a')
    g.declare_reviewed_scope((
        'stock_me', 'stock_s5', 'stock_anneal_condition', 'stock_adapter_anneal', 'stock_tn5',
        'stock_coupling', 'stock_load', 'stock_dilution_buffer', 'stock_dilute',
        'stock_aliquot', 'loaded_stock_components', 'tagment_condition', 'tagment',
        'tn5_stop_stock', 'tn5_stop', 'sds_quench_stock', 'sds_quench', 'gap_stock',
        'gap', 'gap_clean_condition', 'gap_clean', 'uv_nick_stock', 'uv_nick',
    ), 'Published PMC11231365 Methods lines 176–184, transposon complex to daughter-strand nicking')
    g.declare_reviewed_scope((
        'tag1', 'tag1_stock', 'tag1_oligo_0', 'exo1', 'exo1_stock', 'tag1_clean',
        'tag1_clean_condition', 'tag2', 'tag2_stock', 'tag2_oligo_0', 'exo2', 'exo2_stock',
        'tag2_clean', 'tag2_clean_condition',
    ), 'Published PMC11231365 Methods lines 188–190, separate strand tagging reactions')
    g.declare_reviewed_scope((
        'pcr_clean', 'pcr_clean_condition', 'other_cell_amplicons', 'long_clean1',
        'long_clean1_condition', 'long_clean2', 'long_clean2_condition', 'size_qc', 'ont_aliquot',
    ), 'Published PMC11231365 Methods line 194, recovery, pooling and selection before sequencing')
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected source scope only; incomplete linked-source/whole molecular review, no accepted absence claim.'))
    return g

PAGE_FILE = 'nanostrand-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'NanoStrand-seq — private source preview'
    parts = ['<!doctype html><html lang="en">', head(title),
             '<main class="wrap">', f'<h1>{title}</h1>',
             info('Selected GM12878 genomic library. Exact initial primer registers and '
                  'native sequencing adapter contacts remain open.')]
    for slot in (AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW):
        parts.append(render_annotations(graph, slot))
    parts.append('<h2 id="sequencing-readout">Sequencing readout</h2>')
    parts.append('<p>A variable-length nanopore read contains genomic sequence '
                 'and barcodes at its ends. Their combination identifies a cell. '
                 'A template read starts with the second barcode and ends in the '
                 'reverse-complemented first barcode. Non-template reads have '
                 'the opposite arrangement and are reoriented in analysis.</p>')
    parts.append('<p>GM12878 run SRR27447640 stores one read per spot. The archive '
                 'names cell sc0333. The diagram below uses a separately '
                 'identified workbook cell.</p>')
    cell, first_barcode, second_barcode = BARCODE_EXAMPLE
    example = amplified_reference(first_code=first_barcode, second_code=second_barcode)
    parts.append(info(f'The authors’ demultiplexing workbook assigns Bar9 first and Bar1 '
                      f'second to HG001 cell {cell}. Its linked FASTA provides the two '
                      'distinct 24-base sequences. Supplementary Table S1 repeats one string '
                      'for those names. The example uses the computational assignments. The '
                      'physical oligo orders and this cell’s accession crosswalk remain open.'))
    parts.append(panel(Scene.duplex(list(example)).rows(),
                       caption='INFERRED — tagged genomic duplex with the example cell’s barcode pair'))
    parts.append(info('The Methods specify a 3′ amino group on the ME oligo. Supplementary '
                      'Table S1 lists the 5′ phosphate and omits the amino group.'))
    for endpoint, plan in graph.sequencing.items():
        stages = graph.materials
        start = stages['tag2_clean_kept']
        retained = Workflow(MolecularState(start.label, tuple(start.state.rows())),
                            track_graph=False)
        for material, title, description in (
            ('pcr_product', 'The duplex acquires both copied barcodes',
             'The copied genomic duplex retains the end barcodes.'),
            ('long_clean2_kept', 'Long fragments continue from the pool',
             'The retained fraction feeds sequencing-library preparation.'),
            ('ont_recovered', 'The ligated library carries the sequencing adapter',
             'The adapter junction remains unresolved.'),
        ):
            state = stages[material]
            retained.react(title, state.state.rows(), name=state.label, note=description)
        parts.extend(('<h2>From the tagged strands to the sequenced library</h2>',
                      workflow_panel(retained),
                      '<details><summary>Read table and run evidence</summary>',
                      read_spec_table(
                          (read_spec('Read 1', 'variable', 'Genomic sequence with '
                                     'cell and strand identifiers at the read ends', 'extract_then_include'),),
                          plan.limitation),
                      '</details>',
                      '<details><summary>Full strand-tagging and library preparation</summary>',
                      workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>'))
    parts.extend((
        '<details><summary>Amplicon quantification for pooling</summary>',
        '<p>The Qubit result informs equal-amount pooling of the retained cell amplicons.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'quant_measured', stop_steps={'quant'})),
        '</details>',
    ))
    for slot in (AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING):
        parts.append(render_annotations(graph, slot))
    parts.append('</main></html>')
    return '\n'.join(parts)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Tagment consumes produced loaded-stock components',[(i.material,i.role)for i in g.steps['tagment'].inputs if i.role in {R.CATALYST,R.STRUCTURAL}],[('loaded_tn5_component',R.CATALYST),('loaded_adapter_component',R.STRUCTURAL)])
    c('Raw loading stocks added only once',tuple(sum(i.material==key for st in g.steps.values()for i in st.inputs)for key in ('stock_me','stock_s5','stock_tn5')),(1,1,1))
    c('Prepared stock remainder explicit',g.terminals['loaded_stock_remainder'].disposition,Disposition.UNRESOLVED)
    c('Source S5 whole ordering',ADAPTOR_S5,'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG')
    c('BrdU nicking follows gap-fill cleanup',g.steps['uv_nick'].inputs[0].material,'gap_clean_kept')
    c('First strand tag precedes ExoI',g.steps['exo1'].inputs[0].material,'tag1_product')
    c('Second strand tag follows first cleanup',g.steps['tag2'].inputs[0].material,'tag1_clean_kept')
    c('Separate second ExoI addition',g.steps['exo2'].inputs[0].material,'tag2_product')
    c('PCR uses cleaned twice-tagged preparation',g.steps['pcr'].inputs[0].material,'tag2_clean_kept')
    c('One amplification-primer species',sum(p.role==R.STRUCTURAL for p in g.steps['pcr'].inputs),1)
    c('First whole primer pattern transcription',''.join(s.top for s in scene('Source first strand tagging primer').strands['oligo'].segs),'ACACTCTTTCCCTACACGACGCTC'+'N'*24+'TCGTCGGCAGCGTCAGATGTG')
    c('Second whole primer pattern transcription',''.join(s.top for s in scene('Source second strand tagging primer').strands['oligo'].segs),'ACACTCTTTCCCTACACGACGCTC'+'N'*24+'TCGTCGGCAGCGTCAGATGTG')
    c('Source ME3prime NH2 retained',chemistry('Source ME short5P3NH2')['three_prime'],'NH2')
    c('Long-fragment selection after pool',g.steps['long_clean1'].inputs[0].material,'pool_product')
    source_dir = sources_root() / Path(__file__).resolve().parents[1].name
    fasta = Source(source_dir / 'gh_nanopore_96_barcodes.fasta',
                   'Author-linked NanoStrand-seq demultiplexing barcode FASTA')
    if have(c, fasta, label='Author barcode FASTA'):
        lines = fasta.path.read_text().splitlines()
        codebook = dict(zip(lines[::2], lines[1::2], strict=True))
        c('The author Bar9 and Bar1 barcode sequences',
          (codebook['>Bar9'], codebook['>Bar1']), BARCODE_EXAMPLE[1:])
    workbook = Source(source_dir / 'gh_NanoStrandSeq.xlsx.txt',
                      'Author-linked NanoStrand-seq demultiplexing assignment workbook')
    if have(c, workbook, label='Author per-cell assignment workbook'):
        row = next(line.split('\t') for line in workbook.path.read_text().splitlines()
                   if line.split('\t')[1:2] == [BARCODE_EXAMPLE[0]])
        c('The author workbook assigns Bar9 first and Bar1 second to the displayed cell',
          tuple(row[5:7]), ('9', '1'))
    c('Unselected pool not silently consumed',g.terminals['ont_aliquot_rest'].disposition,Disposition.UNRESOLVED)
    src=Source(sources_root()/Path(__file__).resolve().parents[1].name/'s41421-024-00694-9_supp_41421_2024_694_MOESM2_ESM.xlsx','Published supplementaryTableS1 at doi10.1038/s41421-024-00694-9')
    if have(c,src,label='original workbook barcode context'):
        import zipfile,xml.etree.ElementTree as E
        ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
        with zipfile.ZipFile(src.path)as z:
            shared=[''.join(x.itertext())for x in E.fromstring(z.read('xl/sharedStrings.xml'))]
            sh=E.fromstring(z.read('xl/worksheets/sheet2.xml'));rows=sh.findall('m:sheetData/m:row',ns)
            values=[shared[int(row.find("m:c[@r='B"+row.attrib['r']+"']/m:v",ns).text)]for row in rows[7:]]
            c('Original TableS1 sequence column whole barcode rows',values,['AATGATACGGCGACCACCGAGATCT']*40)
            c('Original first whole ordering template',shared[int(rows[4].find("m:c[@r='B5']/m:v",ns).text)],'ACACTCTTTCCCTACACGACGCTC[Bar1-24]TCGTCGGCAGCGTCAGATGTG')
            c('Original second whole ordering template',shared[int(rows[5].find("m:c[@r='B6']/m:v",ns).text)],'ACACTCTTTCCCTACACGACGCTC[Bar49-64]TCGTCGGCAGCGTCAGATGTG')
    c('Private partial graph remains incomplete',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
