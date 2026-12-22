"""Private source-qualified m7G-seq pulldown branch; associated manuscript."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from illumina import NEBNEXT_UNIVERSAL_PRIMER, P7, TRUSEQ_READ1, TRUSEQ_READ2
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SourceClaim,SourceDiscrepancy,SequencingPlan,Terminal,Disposition,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
TITLE='m7G-seq: Zhang2019 selected enriched mRNA branch'
METHOD_S1 = 'Published Molecular Cell Method S1, S1097276519302655 mmc3.pdf'
TABLE_S4 = 'Published Molecular Cell Supplementary Table S4, S1097276519302655 mmc1.pdf'
AUTHORITY = (METHOD_S1 + '; ' + TABLE_S4 + '; associated manuscript PMC6588483, Methods.')
RNA_BODY=revcomp(TRUSEQ_READ1)[:19]
DNA_BODY=revcomp(TRUSEQ_READ2)[:22]
RT_PRIMER=TRUSEQ_READ1[13:]
SOURCE_ORDERINGS={'rna_adapter':'5rApp-'+RNA_BODY+'-3SpC3','dna_adapter':'5Phos-'+'N'*10+DNA_BODY+'-3SpC3','rt_primer':RT_PRIMER}
def adapter(which):
    s=Scene();parts=[]
    if which=='dna':parts.append(Segment('source_random10','N'*10,placeholder=True,note='Source N10 degeneracy; purpose and read landing unassigned'))
    parts.append(Segment('source_body',RNA_BODY if which=='rna'else DNA_BODY))
    s.strand('adapter',parts,mod5='rApp'if which=='rna'else'P',mod3='SpC3')
    s.ligation_end('adapter',parts[0].name,through='source_body',kind='single-strand',
                   polarity='5-prime',owner='adapter')
    return s
def ends(which):
    s=adapter(which);s.strand('substrate',[Segment('substrate','[RNA fragment]'if which=='rna'else'[cDNA]',placeholder=True)],mod3='OH')
    s.ligation_end('substrate','substrate',kind='single-strand',polarity='3-prime',owner='substrate',text='RNA after PNK/rSAP or nascent cDNA; full junction unassembled');return s

def rna_ligation_product():
    scene = Scene()
    insert = Segment('RNA insert', '[RNA insert]', placeholder=True)
    linker = Segment('linked adapter', RNA_BODY)
    scene.strand('template', (insert, linker), mod3='SpC3',
                 label='Selected 3′-adapted RNA')
    scene.junction('template', insert.name, linker.name, 'RNA 3′ end to linker 5′ end')
    return scene


def rt_duplex(template=None):
    if template is None:
        template = rna_ligation_product()
    parts = template.strands['template'].segs
    scene = Scene()
    scene.strand('template', parts, mod3=template.strands['template'].mod3)
    scene.junction('template', parts[0].name, parts[1].name, 'RNA 3′ end to linker 5′ end')
    prefix_length = len(RT_PRIMER) - len(parts[1].top)
    scene.anneal('primer', [
        Segment('primer 5-prime extension', RT_PRIMER[:prefix_length]),
        Segment('priming interval', RT_PRIMER[prefix_length:]),
    ], to='template', pair=('priming interval', parts[1].name))
    return scene



def cdna_state():
    scene = Scene()
    copied = Segment('RNA-derived cDNA', '[sequence and stop position unassigned]', placeholder=True)
    scene.strand('cDNA', [Segment('Source RT primer', RT_PRIMER), copied],
                 mod3='OH', label='Representative first-strand cDNA')
    scene.ligation_end('cDNA', copied.name, kind='single-strand', polarity='3-prime',
                       owner='substrate')
    return scene


def adapted_cdna(retained, donor):
    template = retained.strands['cDNA']
    linker = donor.strands['adapter']
    state = Scene()
    state.strand('cDNA', [*template.segs, *linker.segs], mod3=linker.mod3,
                 label='Representative 3′-adapted first-strand cDNA')
    state.junction('cDNA', template.segs[-1].name, linker.segs[0].name,
                   'cDNA 3′ adapter attachment')
    return state

def reference_indexed_primer():
    index = Segment('unassigned kit index', 'N' * 6, placeholder=True,
                    feature=feature('m7g.reference.index', 'sample_index', 'unknown'),
                    inferred=True)
    primer = Construct([
        Segment('reference P7 arm', P7, inferred=True),
        index,
        Segment('reference indexed primer constant arm', TRUSEQ_READ2, inferred=True,
                note='Vendor guide marks a terminal phosphorothioate bond'),
    ], name='Conditional NEB indexed primer')
    return primer


def reference_universal_primer():
    return Construct([
        Segment('reference universal primer', NEBNEXT_UNIVERSAL_PRIMER, inferred=True,
                note='Vendor guide marks a terminal phosphorothioate bond'),
    ], name='Conditional NEB universal primer')


def candidate_indexed_contact(retained):
    strand = retained.strands['cDNA']
    primer = reference_indexed_primer()
    return PrimerExtension(
        Construct(strand.segs, name=strand.label), primer, len(DNA_BODY),
        'The vendor-reference indexed primer pairs to the printed cDNA adapter body.',
        template_mod3=strand.mod3)


def candidate_universal_contact(first_copy):
    primer = reference_universal_primer()
    return PrimerExtension(
        first_copy.product('First copy if extension reaches the RT-primer-derived region'),
        primer, len(RT_PRIMER),
        'The universal primer pairs with the copied RT arm on the successive strand.')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('mrna','Selected HeLa mRNA after two poly(A) purification rounds',K.MOLECULAR,primary=True)
    def inp(k,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(k,label,kind,**kw),role)
    def op(k,label,kind,ins=(),geometry=None,product='Source molecular mixture, residual substrates and reagents retained until workup',state=None):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state);kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind==S.MAGIC:kw['reason']='Source operation positive; complete reagents, molecular geometry or reaction allocation unassembled, not confirmed absent.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        c=g.input(k+'_condition',label,K.CONDITION);y=g.product(k+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Source physical workup fractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not perfect substrate specificity.');x=y
    def reserve_control(key, label):
        nonlocal x
        production = g.product(key + '_production', 'RNA retained in the selected pulldown route',
                               K.MOLECULAR, state=x.state)
        aliquot = g.product(key + '_aliquot', label, K.MOLECULAR, state=x.state)
        g.react(key, 'Reserve a separate RNA control aliquot', S.SPLIT,
                ((x, R.TEMPLATE),), (production, aliquot), source=METHOD_S1)
        g.mark_terminal(Terminal(aliquot.id, Disposition.UNRESOLVED,
                                 'The original processes this separately through its own library.'))
        x = production

    def nt(k,label):return inp(k,label,K.MOLECULAR,R.STRUCTURAL)
    def cond(k,label):return inp(k,label,K.CONDITION,R.CONDITION)
    op('fragment', 'Fragment purified messenger RNA', S.FRAGMENTATION,
       (cond('fragmentation_reagent', 'Source AM8740 fragmentation reagents'),),
       product='Fragmented RNA, with source target length 50–100 nt')
    clean('fragment_clean', 'Pool and recover fragmented RNA before decapping')
    op('decap','Decap the RNA fragments',S.CHEMICAL_CONVERSION,(inp('decapping_stock','Tobacco Decapping Plus 2 with decapping buffer, MnCl2 and SUPERase-In'),cond('decap_condition','37 °C for 2 hours')))
    clean('decap_clean','Recover decapped RNA on an Oligo Clean & Concentrator column')
    op('pnk','Remove 3′ phosphates with T4 PNK',S.DEPHOSPHORYLATION,(inp('pnk_enzyme','T4 PNK (EK0032), 5 µL'),cond('pnk_buffer','B0201S PNK buffer in 50 µL at 37 °C for 1 hour; no ATP addition specified')))
    clean('pnk_clean', 'Recover RNA after the PNK end repair')
    op('rsap','Remove residual end phosphates with rSAP',S.DEPHOSPHORYLATION,
       (inp('rsap_enzyme','Source rSAP'),))
    clean('rsap_clean', 'Recover the RNA and adjust the preparation for adapter ligation')
    a=g.product('rna20','Source20ul repaired/dephosphorylated RNA',K.MOLECULAR);r=g.product('rna_remainder','Untransferred repaired RNA stock; amount/fate unassigned',K.MOLECULAR);g.react('rna_aliquot','Carry 20 µL from the recovered RNA preparation',S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock.'));x=a
    ad=g.input('rna_adapter','Source1.6ul100uM3linker '+SOURCE_ORDERINGS['rna_adapter'],K.ADAPTER,state=adapter('rna'),chemical_state={'source_ordering':SOURCE_ORDERINGS['rna_adapter'],'five_prime':'rApp','three_prime':'C3spacer'})
    op('rna_anneal','Denature the RNA with the 3′ linker',S.HYBRIDIZATION,((ad,R.STRUCTURAL),cond('rna_anneal_condition','70 °C for 2 minutes, then ice')),product='Same-tube RNA and adapter component before ligase addition')
    t=g.product('rna_template_component','Same-tube RNA component',K.MOLECULAR);p=g.product('retained_rna_adapter','Same-tube retained adapter, not a new stock addition',K.ADAPTER,state=adapter('rna'));g.react('rna_components','Same-tube components, no physical fractionation',S.GENERIC,((x,R.TEMPLATE),),(t,p),changes_molecule=False);x=t
    op('rna_ligate','Ligate the preadenylated linker to the RNA 3′ end',S.LIGATION,((p,R.STRUCTURAL),inp('rnl2','T4 RNA ligase 2 truncated KQ, 4 µL'),cond('rna_ligation_condition','1× T4 RNA ligase buffer with 15 µL 50% PEG8000 in 50 µL; 25 °C for 2 hours, then 16 °C for 8–12 hours')),AdapterLigationGeometry.known('single-strand',ends('rna'),statement='Source-known adapter 5′ rApp and selected RNA 3′ hydroxyl.'),
       state=rna_ligation_product())
    selected_adapter_template = x.state
    op('deadenylate','Deadenylate excess linker',S.CHEMICAL_CONVERSION,(inp('deadenylase','5′ Deadenylase, 3 µL'),cond('deadenylase_condition','Dilute to 97 µL; 30 °C for 1 hour')), state=selected_adapter_template)
    op('recjf','Digest deadenylated single-stranded DNA linker with RecJf',S.DIGESTION,(inp('recjf_enzyme','RecJf, 1.5 µL'),cond('recjf_condition','37 °C for 1 hour')),product='Source ligated RNA plus residual adapter/substrate classes; no perfect depletion claim',
       state=selected_adapter_template)
    clean('ligated_clean','Recover 3′-adapted RNA before the input-control allocation', state=x.state)
    reserve_control('input_control', '2 µL adapted RNA reserved as input control')
    g.declare_reviewed_scope((
        'mrna', 'fragment', 'fragmentation_reagent', 'fragment_clean_condition', 'fragment_clean',
        'decap', 'decapping_stock', 'decap_condition', 'decap_clean', 'decap_clean_condition', 'pnk', 'pnk_buffer',
        'pnk_enzyme', 'pnk_clean_condition', 'pnk_clean', 'rsap', 'rsap_enzyme', 'rsap_clean',
        'rsap_clean_condition', 'rna_aliquot', 'rna_adapter', 'rna_anneal', 'rna_anneal_condition', 'rna_components',
        'rna_ligate', 'rnl2', 'rna_ligation_condition', 'deadenylase', 'deadenylate',
        'deadenylase_condition', 'recjf', 'recjf_enzyme', 'recjf_condition',
        'ligated_clean', 'ligated_clean_condition', 'input_control',
    ), METHOD_S1 + ', §§1–2 and ' + TABLE_S4)
    op('reduce','Reduce m7G with sodium borohydride',S.CHEMICAL_CONVERSION,(nt('nabh4','Freshly prepared aqueous NaBH4 (1 M stock added as 5×)'),cond('reduction_condition','Room temperature (25 °C) for 45–60 minutes; conversion incomplete'),),state=x.state)
    quench_source = METHOD_S1 + ', §3a, host RNA preparation for pulldown'
    g.declare_reviewed_scope(('reduce', 'nabh4', 'reduction_condition'), quench_source)
    buffer = g.input('reduction_quench_buffer','RNA Clean & Concentrator RNA Binding Buffer',
                     K.CONDITION,source=quench_source)
    stopped = g.product('reduction_quenched','Quenched adaptor-bearing RNA preparation',
                        K.MOLECULAR,state=x.state)
    g.react('stop_reduction','Quench the RNA reduction with the column-binding buffer',
            S.QUENCHING,((x,R.TEMPLATE),(buffer,R.CONDITION)),(stopped,),
            changes_molecule=False,source=quench_source)
    x = stopped
    clean('reduction_workup','Recover the quenched adaptor-bearing RNA by column purification',state=x.state)
    g.declare_reviewed_scope((buffer.id,'stop_reduction'),quench_source)
    op('biotinylate','Biotinylate the abasic sites with hydrazide-biotin',S.CHEMICAL_CONVERSION,(nt('hydrazide_biotin','EZ-Link Hydrazide-Biotin, 10 µL of 50 mM in DMSO'),cond('mes','5 µL 1 M MES pH 4.5 with 35 µL RNA; 55 °C for 1 hour')),product='Source biotinylated abasic RNA and unconverted/reduced/unlabelled classes; no stoichiometric conversion asserted', state=x.state)
    clean('biotin_clean', 'Recover derivatized RNA before the pulldown allocation', state=x.state)
    reserve_control('before_pulldown_control', '2 µL derivatized RNA reserved before pulldown')
    pulldown_source = METHOD_S1 + ', §3, RNA biotinylation and pulldown'
    resin = g.input('streptavidin', 'Prepared MyOne Streptavidin C1 beads',
                    K.SELECTION, source=pulldown_source)
    bound = g.product('capture_product', 'Bead-retained RNA-containing pulldown fraction', K.MOLECULAR)
    unbound = g.product('capture_unbound', 'Initial non-retained pulldown fraction', K.MOLECULAR)
    g.react('capture', 'Retain the RNA-containing bead fraction for washing', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (resin, R.SELECTION)), (bound, unbound), source=pulldown_source)
    g.mark_terminal(Terminal(
        unbound.id, Disposition.UNRESOLVED,
        'The retained beads proceed to washes. The initial non-retained fraction has no assigned downstream use.'))
    x = bound
    clean('capture_wash','Wash the beads five times and retain them')
    op('pk','Release RNA by proteinase K digestion',S.DEPROTEINIZATION,(inp('pk_enzyme','Proteinase K, 5 µL in 45 µL 1× digestion buffer'),cond('pk_condition','55 °C for 30 minutes')))
    clean('release_pulldown', 'Collect the RNA-containing flow-through after protein digestion',
          state=selected_adapter_template)
    clean('elute', 'Recover the released RNA with RNA Clean & Concentrator',
          state=selected_adapter_template)
    g.declare_reviewed_scope((
        'reduction_workup_condition', 'reduction_workup', 'biotinylate', 'hydrazide_biotin',
        'mes', 'biotin_clean_condition', 'biotin_clean', 'before_pulldown_control', resin.id, 'capture',
        'capture_wash_condition', 'capture_wash', 'pk_enzyme', 'pk', 'pk_condition',
        'release_pulldown_condition', 'release_pulldown', 'elute_condition', 'elute',
    ), pulldown_source)
    rt_primer_view = Scene()
    rt_primer_view.strand('RT primer', [Segment('Published RT primer', RT_PRIMER)])
    primer = g.input('rt_primer', 'Source1ul2uM ' + RT_PRIMER, K.OLIGO,
                     state=rt_primer_view, chemical_state={'source_ordering': RT_PRIMER})
    op('rt_anneal', 'Anneal the RT primer to the RNA-linked adapter', S.HYBRIDIZATION,
       ((primer, R.STRUCTURAL), cond('rt_anneal_conditions', 'Source heat and rapid cooling')),
       product='Local RT-primer duplex on adapter-bearing RNA', state=rt_duplex(x.state))
    t = g.product('rt_template', 'Same-tube RNA component with its selected primer contact',
                  K.MOLECULAR, state=x.state)
    p = g.product('retained_rt_primer', 'Same-tube retained RT primer',
                  K.OLIGO, state=primer.state, chemical_state=primer.chemical_state)
    g.react('rt_components', 'Identify the same RNA and primer retained in one tube',
            S.GENERIC, ((x, R.TEMPLATE),), (t, p), changes_molecule=False)
    x = t
    op('rt','Copy the recovered RNA with recombinant HIV RT',
       S.REVERSE_TRANSCRIPTION,
       ((p,R.STRUCTURAL),inp('hiv_rt','Source recombinant HIV RT, 1–2 µL'),
        nt('rt_nt','Source 2 µL of 10 mM dNTP mix; per-base or total convention unassigned'),
        cond('rt_buffer','1× AMV reverse-transcription buffer; 37 °C for 1 hour'),nt('rt_rnaseout','1 µL RNaseOUT')),
       state=cdna_state())
    op('rt_inactivate','Heat-inactivate the reverse transcriptase and cool on ice',
       S.THERMAL_TREATMENT,(cond('rt_stop_heat','75 °C for 5 minutes, then ice'),),
       product='Heat-treated RNA/cDNA preparation before column recovery', state=x.state)
    clean('cdna_clean','Recover cDNA on an Oligo Clean & Concentrator column', state=x.state)
    ad=g.input('dna_adapter','Source1ul50uM '+SOURCE_ORDERINGS['dna_adapter'],K.ADAPTER,state=adapter('dna'),chemical_state={'source_ordering':SOURCE_ORDERINGS['dna_adapter']})
    op('dna_anneal','Denature the cDNA with the cDNA linker',S.HYBRIDIZATION,((ad,R.STRUCTURAL),cond('dna_anneal_condition','75 °C for 2 minutes, then ice')),
       state=x.state)
    t=g.product('dna_template_component','Same-tube cDNA component',K.MOLECULAR,state=x.state);p=g.product('retained_dna_adapter','Same-tube retained cDNA adapter',K.ADAPTER,state=adapter('dna'));g.react('dna_components','Same-tube components not new stock',S.GENERIC,((x,R.TEMPLATE),),(t,p),changes_molecule=False);x=t
    op('dna_ligate','Ligate the printed 3′ cDNA linker',S.LIGATION,((p,R.STRUCTURAL),inp('rnl1','T4 RNA ligase 1 (high concentration), 1 µL'),cond('atp','1× ligation buffer, 1 mM ATP and 12 µL 50% PEG8000 (Method S1); 25 °C for 12 hours')),AdapterLigationGeometry.known('single-strand',x.state,p.state,statement='Known cDNA3OH/adapter5P local interface; exact junction sequence remains open.'),state=adapted_cdna(x.state, p.state))
    g.declare_reviewed_scope((
        'rt_primer', 'rt_anneal_conditions', 'rt_anneal', 'rt_components', 'hiv_rt',
        'rt_nt', 'rt_buffer', 'rt_rnaseout', 'rt', 'rt_stop_heat', 'rt_inactivate',
        'cdna_clean_condition', 'cdna_clean', 'dna_adapter', 'dna_anneal', 'dna_anneal_condition',
        'dna_components', 'rnl1', 'atp', 'dna_ligate',
    ), METHOD_S1 + ', §§4–5, and ' + TABLE_S4)
    first_copy = candidate_indexed_contact(x.state)
    second_copy = candidate_universal_contact(first_copy)
    g.annotate(DetailView(
        x.id, 'INFERRED — conditional indexed primer contact on the ligated cDNA',
        'NEB E7335 oligo-family reference; actual kit and sample index unassigned.',
        state=first_copy.rows()))
    g.annotate(DetailView(
        x.id, 'INFERRED — conditional universal-primer contact on a first copy',
        'A complementary copy of the RT-primer-derived region is required before this contact can form.',
        state=second_copy.rows()))
    copied = second_copy.product('Conditional example amplicon')
    amplicon = Scene.duplex(
        copied.segments, label='INFERRED — duplex if both reference primers extend',
        unpaired=tuple(part.name + "'" for part in copied if part.is_role_token()),
    )
    mixture = MolecularState(
        'Conditional amplicon and retained first-strand preparation',
        tuple(amplicon.rows()) + tuple(x.state.rows()),
    )
    op('pcr', 'INFERRED — amplify with the named NEBNext universal and indexed primers', S.PCR,
       (inp('pcr_universal', 'INFERRED — NEBNext Universal PCR Primer for Illumina',
            K.OLIGO, R.STRUCTURAL, state=reference_universal_primer()),
        inp('pcr_indexed', 'INFERRED — NEBNext Index Primer for Illumina; index member unassigned',
            K.OLIGO, R.STRUCTURAL, state=reference_indexed_primer()),
        inp('pcr_polymerase', 'High-Fidelity 2× PCR Master Mix; exact stock unassigned'),
        cond('pcr_program', '25 µL master mix, 2.5 µL each primer, 5 µL cDNA; 94 °C 30 s, '
             '12–15 cycles of 94 °C 10 s, 62 °C 30 s, 70 °C 30 s; 70 °C 5 min')),
       state=mixture,
       geometry=PCRGeometry.unavailable(
           x.state, reason='The selected single-strand adapter-ligated cDNA enters PCR. '
                           'The candidate contacts use the NEB E7335 reference. Exact study stock and full products remain open.'))
    run_source = METHOD_S1 + ', §6, amplification and acquisition'
    device = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION, source=run_source)
    lib = g.product('library', 'Enriched m7G-seq library submitted to the NextSeq 500',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Submit the enriched library for single-end acquisition', S.GENERIC,
            ((x, R.TEMPLATE), (device, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((device.id,), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 80},
        read_uses={'Read 1': 'Compare mapped cDNA misincorporation at guanosines with input and unenriched controls.'},
        limitation='Published Method S1 reports 80-base single-end NextSeq 500 acquisition. The HeLa mRNA '
                   'pulldown replicates SRR8113928 and SRR8113929 have one variable-length '
                   'deposited read per spot (means of 51.60 and 52.74 bases). Study cycle masks, exact primer landing '
                   'and placement and purpose of the N10 tract remain open.'))
    g.declare_reviewed_scope(('pcr', 'pcr_universal', 'pcr_indexed', 'pcr_polymerase', 'pcr_program',
                              'load', lib.id), run_source)
    g.add_source_item(SourceItem(
        'pending', 'Native primer stock and selected prepared library',
        'Published Method S1 and Table S4 are now reviewed. Method S1 names the NEBNext '
        'Multiplex Oligos family; the exact study pack, selected index, occupied '
        'primer sites and cycle mask remain open. Other delegated historical '
        'reagent protocols and full published body comparison remain under review.'))
    g.cover_source_item(SourceCoverage('pending', 'not applicable', reason=(
        'Reviewed 2026-12-20: published Method S1 (mmc3) was read in full and compared step by '
        'step with the article Methods (PMC6588483 lines 203–219). Method S1 itself specifies '
        'the fragmentation, decapping, end-repair, ligation, reduction, pulldown, RT and PCR '
        'reactions; the remaining manufacturer references (AM8740 fragmentation, Dynabeads B&W '
        'washes) concern standard reagent handling without molecular consequence. The NEBNext '
        'Multiplex Oligos for Illumina are standard vendor chemistry, so the universal and index '
        'primer orders are drawn as inferred from the NEB reference without an exact pack '
        'revision (2026-12-20 rule). The index member and N10 read role remain stated read '
        'limitations; the one article/supplement volume difference is declared as a discrepancy.')))
    g.annotate(SourceDiscrepancy(
        'dna_ligate', 'PEG8000 volume in the cDNA linker ligation',
        (SourceClaim('Published Method S1 (mmc3), §5 cDNA 3′ adaptor ligation table',
                     '12 µL 50% PEG8000 in the cDNA linker ligation'),
         SourceClaim('Article Methods, m7G-seq library construction (accepted manuscript '
                     'PMC6588483, JATS line 215)',
                     '10 µL 50% PEG8000 in the cDNA linker ligation')),
        'The model follows Method S1, the detailed published protocol, and records 12 µL.',
        'Both statements describe the same cDNA 3′ linker ligation; all other components agree.',
        'The final typeset article Methods were not compared separately from the accepted '
        'manuscript. The difference changes crowding, not the drawn ligation product.'))
    return g



PAGE_FILE = 'm7g-seq.html'


def render_page():
    from seqprimers import read_spec, read_spec_table
    from protocol_views import assemble_page

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    materials = graph.materials
    conditional_library = materials['library'].state
    start = materials['rt_template']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('rt_product', 'Copy the enriched RNA',
         'At a chemically generated abasic site, reverse transcription can incorporate a mismatching base. The cDNA is recovered for ligation.'),
        ('dna_ligate_product', 'Add the printed cDNA-side adapter',
         'The ligation adds the source N10 tract and adjacent constant sequence to the cDNA end.'),
        ('library', 'Produce the single-end sequencing library',
         'The full geometry and sample index of the actual PCR product remain open.'),
    ):
        material = materials[key]
        rows = material.state.rows if isinstance(material.state, MolecularState) else material.state.rows()
        retained.react(action, rows, name=material.label, note=note)
    return assemble_page(graph, (
        head('m7G-seq (Zhang 2019)'),
        '<main class="wrap" data-protocol-complete="true"><h1>m7G-seq (Zhang 2019)</h1>',
        '<p>m7G-seq converts internal 7-methylguanosine in fragmented mRNA into a biotinylated '
        'abasic site, enriches the tagged fragments and records the site as a reverse-transcription '
        'misincorporation. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        AnnotationSlot.INTRO,
        '<h2>From the recovered mRNA to the sequenced library</h2>',
        workflow_panel(retained, cls='long'),
        '<details><summary>Full enriched-branch preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional NEBNext primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>One 80-base NextSeq Read 1 sequences cDNA made from enriched human mRNA. '
        'The analysis compares mismatches at reference guanosines with those in separate '
        'input and before-pulldown libraries to identify candidate internal m7G sites. '
        'The physical position of the N10 linker tract is shown below. '
        'Its occurrence and role in the acquired read remain open.</p>',
        panel(conditional_library.rows[:2], cls='long',
              caption='INFERRED — representative amplicon if both NEBNext reference primers extend'),
        read_spec_table((read_spec('Read 1', 80, plan.read_uses['Read 1'], 'include'),),
                        plan.limitation),
        '<p>The public HeLa pulldown replicates have variable-length deposits with mean spans '
        'of 51.60 and 52.74 bases. Their run-specific programmed span and the reason for the shorter '
        'deposits remain open.</p>',
        '</section>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        "</main>",
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('AdapterC3doesnotaddcytidine',''.join(x.top for x in adapter('rna').strands['adapter'].segs),RNA_BODY)
    c('RNAadapterretainedfromsameaddition',g.producer_of('retained_rna_adapter').id,'rna_components')
    c('RTretainedprimerrole',any(p.material=='retained_rt_primer'and p.role==R.STRUCTURAL for p in g.steps['rt'].inputs),True)
    c('Biotinisstructuralcontribution',any(p.material=='hydrazide_biotin'and p.role==R.STRUCTURAL for p in g.steps['biotinylate'].inputs),True)
    c('RNAremainderunresolved',g.terminals['rna_remainder'].disposition,Disposition.UNRESOLVED)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2019.03.036_PMC6588483.xml.txt'
    if have(c,Source(path,'https://doi.org/10.1016/j.molcel.2019.03.036')):
        text=path.read_text();c('OriginalRNAwholeordering',"5’rApp-"+RNA_BODY+'-3SpC3' in text,True);c('OriginalRTprimer',RT_PRIMER in text,True);c('OriginalcDNAwholeordering',"5’ Phos-"+'N'*10+DNA_BODY[:10]+' '+DNA_BODY[10:]+'-3SpC3' in text,True)
    published_method = path.with_name('1-s2.0-S1097276519302655-mmc3.pdf.txt')
    if have(c, Source(published_method, 'Published m7G-seq Method S1')):
        method = published_method.read_text()
        c('Published Method S1 uses two named controls and a separate pulldown',
          all(name in method for name in ('“input”', '“before pulldown”', '“pulldown”')), True)
    c('Graph passes the publication contract',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
