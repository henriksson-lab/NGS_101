"""Source-owned NSUN2 methylation-iCLIP partial graph; no predecessor recipe import."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import closed_circle, role
from circular import CircularizationGeometry
from restriction import RestrictionEnzyme
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SourceDiscrepancy,SourceClaim,AnnotationSlot,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from protocol_views import render_annotations
from pcr import PCRGeometry
from protocol_views import deposited_read_layouts
from seqprimers import read_spec, read_spec_table
PAGE_FILE = 'miclip-nsun2-m5c.html'
TITLE = 'NSUN2 m5C miCLIP — cDNA circle opening'
BAMHI = RestrictionEnzyme('BamHI', 'GGATCC', 1, 5)
BAMHI_REFERENCE = 'https://www.neb.com/en-au/products/r0136-bamhi'
ICLIP_REFERENCE = ('https://media.springernature.com/original/springer-static/esm/art%3A'
                   '10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf')
ICLIP_RT_BODY = 'AGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC'
ICLIP_CUT_OLIGO = 'GTTCAGGATCCACGACGCTCTTCAAAA'
DEPOSITED_SAMPLE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1084150'
DEPOSITED_RUN = 'https://www.ncbi.nlm.nih.gov/sra/SRR747665'
UMI_LENGTH=5
PCR_PRIMER_EXCEPTIONS = {
    'pcr': ('mmc9 miCLIP Methods (text lines 608-609) amplify linearized cDNA "using primers '
            'complementary to the adaptor regions" for 25 or 35 cycles and print no primer orders. '
            'The Methods delegate the procedure to König et al. (2010), whose P5/P3 Solexa PCR primers '
            'match the 2010 RT-primer arms; the 2013 inverse adapter arms are not printed, so those '
            'whole predecessor primers are not assigned to this library.'),
}
AUTHORITY='Published PMC3730056 main 86–90, 134, 158 and mmc9 Extended Methods 595–611/Fig. S1; cited König 2010 Supplementary Methods, pp. 2–4 (conditional RT and cut-oligo reference).'
@dataclass(frozen=True)
class TrappedClass:
    attacking_cysteine:int=321
    release_mutant:str='C271A'
    peptide_remnant:bool=False
    def __post_init__(self):
        if self.attacking_cysteine!=321 or self.release_mutant!='C271A':
            raise ValueError('Selected source trapped class requires Cys321 and release-mutant C271A')
    def proteolyze(self):return replace(self,peptide_remnant=True)
    def descriptor(self):
        return dict(attacking_cysteine=self.attacking_cysteine,release_mutant=self.release_mutant,
                    protein_is_nucleotide=False,covalent_connection_retained=True,
                    peptide_remnant_class=self.peptide_remnant,uv_crosslinking=False,
                    scope='Selected qualitative protein/peptide–cytosine-ring class, not complete occupied molecules or atom mapping; exact linkage atom/methylation occupancy/remnant unassembled')
def umi_region():
    return Segment('Five random UMI bases', 'N' * UMI_LENGTH, placeholder=True,
                   feature=feature('nsun2_miclip.umi','umi','random'))


def rt_scene():
    s=Scene();s.strand('RT primer',[role('unassigned 5′ flank'), umi_region(),
        Segment('inverseadapter1','[unassembledadapter1]',placeholder=True),
        Segment('BamHI recognition site', BAMHI.site, inferred=True),
        Segment('inverseadapter2','[unassembledadapter2]',placeholder=True)])
    return s

def bamhi_duplex():
    """Conditional local pairing using the two oligos of the cited iCLIP method."""
    prefixes = (ICLIP_CUT_OLIGO[:n] for n in range(len(ICLIP_CUT_OLIGO), 5, -1))
    paired = next((prefix for prefix in prefixes if revcomp(prefix) in ICLIP_RT_BODY), '')
    target = revcomp(paired)
    if ICLIP_RT_BODY.count(target) != 1 or target.count(BAMHI.site) != 1:
        raise ValueError('the cited cut oligo must match one BamHI-bearing RT window')
    scene = Scene()
    site = Segment('RT-derived cDNA window', target, inferred=True)
    complement = Segment('cut-oligo paired bases', paired, inferred=True)
    tail = Segment('cut-oligo 3′ tail', ICLIP_CUT_OLIGO[len(paired):], inferred=True)
    scene.strand('cDNA', (site,), label='INFERRED — cited iCLIP cDNA circle window')
    scene.anneal('cut_oligo', (complement, tail), to='cDNA',
                 pair=(complement.name, site.name), label='Cited iCLIP cut oligo',
                 unpaired=(tail.name,))
    return scene


def opened_circle(linear_parts):
    scene = Scene()
    upstream, umi, fixed_handle, copied = linear_parts
    cut = fixed_handle.top.index(BAMHI.site) + BAMHI.top_cut
    scene.strand('cDNA', (
        Segment('RT handle at new 5′ end', fixed_handle.top[cut:], inferred=True),
        copied, upstream, umi,
        Segment('RT handle at new 3′ end', fixed_handle.top[:cut], inferred=True),
    ), label='INFERRED — cDNA reopened with the cited fixed handle')
    scene.junction('cDNA', copied.name, upstream.name, 'Former circularization junction')
    return scene


def render_page():
    from page import head, info

    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['proteinase_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('rt_product', 'Copy the recovered RNA using the N5-bearing primer',
         'The primer-derived molecular identifier stays on the cDNA. The copied RNA boundary reports RT stopping.'),
        ('circle_product', 'Circularize the selected cDNA',
         'Closure connects the cDNA stopping end to the primer-derived 5′ end. The fixed handle is conditional on the cited iCLIP reference.'),
        ('bamhi_cut_product', 'INFERRED — reopen the circle at BamHI',
         'The local reference derives new terminal positions while retaining the former closure and N5.'),
        ('library', 'Amplify and recover the retained miCLIP library',
         'The represented library copies retain the N5-bearing cDNA interval. The study PCR and sequencing contacts remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"' + (' data-protocol-complete="true"' if graph.publishable else '') + '><h1>' + TITLE + '</h1>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The five random bases identify original cDNAs. After barcode and adapter trimming, '
        'mapped read stops identify candidate NSUN2 sites.</p>',
        read_spec_table((read_spec('Read 1', 'Run cycles open', plan.read_uses['Read 1'],
                                   'extract_then_include'),),
                        'The matched HEK293 replicate archive contains one fixed 50-base read. '
                        'Its exact barcode positions, instrument mask and sequencing-primer landing remain open.'),
        deposited_read_layouts(plan, 'HEK293 miCLIP replicate 1'),
        info('INFERRED — The 2013 Methods perform miCLIP as described for iCLIP (König et al., 2010). '
             'The fixed RT-primer handles and cut oligo shown here follow that cited method, with the '
             '2013 five-base random barcode. The study did not print its own linker, RT, cut-oligo or '
             'PCR orders, so those handles, the native PCR contacts and the run cycles remain open.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the recovered RNA to the miCLIP library</h2>',
        workflow_panel(retained),
        '<details><summary>Full cDNA circle opening, library PCR and quality-control handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'proteinase'})),
        '</details>',
        f'<p><a href="{BAMHI_REFERENCE}">BamHI recognition and cut site</a> · '
        f'<a href="{ICLIP_REFERENCE}">Cited iCLIP supplement</a> · '
        f'<a href="{DEPOSITED_SAMPLE}">Deposited sample</a> · '
        '<a href="01_miclip-nsun2-m5c.html">Research notes</a></p></main>',
    ))


def protocol_graph():
    g=ProtocolGraph('NSUN2 C271A miCLIP selected HEK293/25cycle route',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','ActualsourceHEK293cells; wholetranscriptome/complexoccupancyunassembled',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,ports=(),product='Actualsourcepreparation; wholeoccupiedmolecules/endclasses/yields/offproductsunassembled',kind=S.MAGIC,chemical_state=None,state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,chemical_state=chemical_state,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive sourceoperation; complete occupied molecular substrates/products and end distributions unassembled, not a source absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Actualretainedsourcefraction; recovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Actualexcludedworkupfraction',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Physicalsourceworkup, no perfect purity claim');x=y
    def split(k,label,qc=False):
        nonlocal x
        y = g.product(k + '_used', label, K.QC if qc else K.MOLECULAR, state=x.state)
        r = g.product(k + '_rest', 'Untransferred stock fraction; amount and fate unassigned',
                      K.MOLECULAR, state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(y,r))
        g.mark_terminal(Terminal((y if qc else r).id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else 'Untransferredstock; amount/fateunassigned'));x=r if qc else y
    op('express_trap','SourceMycNSUN2C271A/Lipofectamine2000;24hharvest, noUV',(
        inp('expression_construct','ActualMycNSUN2C271Aconstruct; wholeplasmid/expressionunassembled',K.MOLECULAR,R.STRUCTURAL),
        inp('transfection','ActualLipofectamine2000/24h')),
        product='Sourcecells containing covalently trappedNSUN2/RNAclass plusfree/non-target/untransfectedclasses',chemical_state=TrappedClass().descriptor())
    op('lyse','Source50mMTris7.4/100mMNaCl/1percentNP40/.1percentSDS/.5percentdeoxycholate',(
        inp('lysis_buffer','Actualsourcelysisbuffer/stockamountsunassigned'),))
    op('nuclease','SourcehighDNase/lowRNaseI;FigS1selected1:1000RNaseI',(
        inp('dnase','ActualDNase; identity/doseunassigned',K.CATALYST,R.CATALYST),
        inp('rnase','ActualRNaseI1:1000dilution; stockactivityunassigned',K.CATALYST,R.CATALYST)))
    clean('clear','Source13,000rpm15min4C; RETAINsupernatant, removepellet')
    bound=g.product('bound','ActualProteinG/antiMyc-boundfraction; purityunassigned',K.MOLECULAR);flow=g.product('flow','Actualnonretainedcapturefraction',K.MOLECULAR)
    g.react('ip','SourceProteinGDynabeads/antiMyc9E10capture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),inp('beads','ActualProteinGDynabeads',K.SELECTION,R.SELECTION),inp('myc_antibody','ActualantiMyc9E10antibody',K.MOLECULAR,R.STRUCTURAL)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Nonretainedfractionlaterfateunassigned'));x=bound
    clean('wash','Sourcestringentwashing/retainboundfraction; formulationsunassembled')
    rna_fragment = role('NSUN2-bound RNA fragment')
    linker_body = role('linker body and distal end unassigned')
    processed_rna = Scene()
    processed_rna.strand('RNA acceptor', (rna_fragment,),
                         label='Representative 3′-processed RNA', mod3='OH')
    processed_rna.mark('RNA acceptor', rna_fragment.name, 'Reacting RNA 3′ hydroxyl')
    op('dephos3', 'Dephosphorylate the RNA 3′ end with T4 PNK', (
        inp('pnk3', 'T4 PNK for 3′ end processing', K.CATALYST, R.CATALYST),
        inp('pnk3_conditions', 'Source processing conditions and doses unassigned')),
        product='3′-OH RNA complex class and other preparation components',
        kind=S.DEPHOSPHORYLATION, state=processed_rna)

    linker = Scene()
    linker.strand('linker donor', (linker_body,),
                  label='Preadenylated linker stock', mod5='App')
    linker.mark('linker donor', linker_body.name, 'Activated linker 5′ end')
    def linked_rna(*, mod5=None):
        scene = Scene()
        scene.strand('linked RNA', (rna_fragment, linker_body),
                     label='Representative linker-ligated RNA', mod5=mod5)
        scene.junction('linked RNA', rna_fragment.name, linker_body.name,
                       text='Sealed RNA 3′–linker 5′ junction; bases unassigned')
        return scene

    op('linker_ligate', 'Ligate the preadenylated linker to the processed RNA', (
        inp('linker', 'Preadenylated linker stock', K.ADAPTER, R.STRUCTURAL,
            state=linker, chemical_state={'source_activation': 'preadenylated'}),
        inp('rna_ligase', 'NEB RNA ligase; isoform and dose unassigned',
            K.CATALYST, R.CATALYST)),
        product='Linker-ligated RNA complex class and other reaction components',
        kind=S.LIGATION, state=linked_rna(),
        geometry=AdapterLigationGeometry.unavailable(
            'The RNA 3′ hydroxyl and linker 5′ activation are shown. Linker bases, '
            'distal modification, and any duplex or splint remain open.',
            processed_rna, linker))
    op('label5', 'Label the linker-ligated RNA at its 5′ end in a separate T4 PNK reaction', (
        inp('pnk5','ActualT4PNKfor5endlabeling; distinctsourceoperation',K.CATALYST,R.CATALYST),
        inp('radio_atp','Actual32P-ATPphosphatedonor; isotopomer/doseunassigned',K.MOLECULAR,R.STRUCTURAL)),
        product='Radiolabelled RNA complex class and co-present unlabelled material',
        kind=S.END_REPAIR, state=linked_rna(mod5='³²P'))
    labelled_linker_state = x.state
    op('elute','SourceeluteproteinRNAcomplexes; detailedreagentsunassembled',
       state=labelled_linker_state)
    clean('gel_membrane','Sourcedenaturinggel/nitrocellulosetransfer/selecthigherMWradioactivesignal; actualdiscardedgel/membraneregions',
          state=labelled_linker_state)
    op('proteinase','SourceProteinaseK/3.5MureaRNArecovery',(
        inp('proteinase_k','ActualProteinaseK',K.CATALYST,R.CATALYST),inp('urea','Actual3.5Murearecoverybuffer')),
        product='RNAwithresidualcovalentpeptideclass plusotherrecoverycomponents; not asserted unmodifiedRNA',
        chemical_state=TrappedClass().proteolyze().descriptor(), state=labelled_linker_state)
    rt=g.input('rt_primer','Actual2013RToligos; inverseadapters/BamHIregion/five-randombarcode; wholeordersunassembled',K.OLIGO,state=rt_scene(),chemical_state={'barcode_random_bases':UMI_LENGTH,'five_prime_phosphate':'unassigned','source_version':'2013five-random; not2010three-random/two-experiment'})
    supplies=g.input('rt_supplies','ActualRTreagentinventory; enzyme/NTidentities/doses/packagingunassembled',K.MOLECULAR)
    enzyme=g.product('rt_enzyme','PositiveRTenzymeclassfromactualinventory',K.CATALYST);nts=g.product('rt_nts','PositiveRTnucleotideclassfromactualinventory',K.MOLECULAR)
    g.react('rt_inventory','Componentinventoryonly; notclaimedpremixedstockornewadditions',S.GENERIC,((supplies,R.TEMPLATE),),(enzyme,nts),changes_molecule=False)
    selected_parts = (role('unassigned 5′ primer flank'), umi_region(),
                      Segment('Cited iCLIP handle and cleavage site', ICLIP_RT_BODY, inferred=True),
                      Segment('Copied cDNA; stop position unassigned', 'X' * 24,
                              placeholder=True, inferred=True))
    selected_first = Scene()
    selected_first.strand('primer-bearing cDNA', selected_parts,
                          label='INFERRED — selected cDNA with N5 and a conditional iCLIP handle')
    op('rt','Copy the recovered RNA with the source N5 primer',((rt,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL)),
       kind=S.REVERSE_TRANSCRIPTION, state=selected_first,
       product='Selected cDNA and co-present RT preparation; exact native stop position unresolved')
    clean('cdna_size','SourceTBEUreacDNAsizepurification; FigS1H/M/Lselectedidentityunassigned, not invented fixed sizecut',
          state=selected_first)
    reference_circle = closed_circle(
        'Representative closed cDNA with conditional iCLIP-derived handle',
        selected_parts,
        closure_label='INFERRED — join the cDNA 3′ end to the primer-derived 5′ end')
    op('circle', 'Circularize the selected cDNA with CircLigase II', (
        inp('circligase', 'Source CircLigase II', K.CATALYST, R.CATALYST),
        inp('circle_conditions', 'Historical circularization buffer and cofactors')),
        product='Source circle preparation with other molecular classes', kind=S.CIRCULARIZATION,
        state=reference_circle, geometry=CircularizationGeometry.known(
            'single-strand intramolecular ligation',
            statement='Supplemental Methods identify CircLigase II closure. The manufacturer requires '
                      'a 5′ monophosphate and a 3′ hydroxyl on the eligible single-stranded cDNA. '
                      'The cited iCLIP handle is a conditional reference. The study oligo order '
                      'and end occupancy across the selected cDNA fraction remain open.'))
    op('bamhi_anneal','INFERRED — the cut oligo pairs across the BamHI site',(
        inp('bamhi_oligo','Reported cut oligo; full 2013 order unresolved',K.OLIGO,R.STRUCTURAL),),
        kind=S.HYBRIDIZATION, product='Conditional local duplex from the cited iCLIP oligos',
        state=bamhi_duplex())
    op('bamhi_cut','INFERRED — BamHI opens the cDNA circle',(
        inp('bamhi','Actual BamHI nuclease',K.CATALYST,R.CATALYST),
        inp('bamhi_conditions','Actual reaction conditions and dose unresolved')),
        kind=S.DIGESTION, product='Opened cDNA circle, selected cut-site geometry',
        state=opened_circle(selected_parts))
    pcrsup=g.input('pcr_inventory','ActualPCRreagents; packaging andidentities/dosesunassembled',K.MOLECULAR)
    f=g.product('pcr_f','Sourceadapter-complementaryforwardprimerclass',K.OLIGO);r=g.product('pcr_r','Sourceadapter-complementaryreverseprimerclass',K.OLIGO);pol=g.product('pcr_pol','ActualDNApolymeraseclass',K.CATALYST);nt=g.product('pcr_nt','ActualPCRnucleotideclass',K.MOLECULAR)
    g.react('pcr_components','ActualPCRinventorycomponents; no inventedkit/premix/freeprimerextraaddition',S.GENERIC,((pcrsup,R.TEMPLATE),),(f,r,pol,nt),changes_molecule=False)
    pcr_scope = 'Published miCLIP Supplementary Experimental Procedures (mmc9), miCLIP pp. 1–2'
    programme = g.input('pcr_programme', 'Published 25-cycle miCLIP branch',
                        K.CONDITION, source=pcr_scope)
    core, umi = selected_parts[-1], selected_parts[1]
    flank = role('Unassigned intervening primer-derived interval')
    amplified = Scene.duplex((core, flank, umi), on=core.name, unpaired=(flank.name + "'",),
                             label='INFERRED — paired amplified cDNA and retained N5')
    amplified.strand('possible original opened cDNA', x.state.strands['cDNA'].segs,
                     label='Independent original cDNA with conditional iCLIP-derived ends')
    amplified.note('top', 'The copied interior is paired. Occupied native primer sites and complete end geometry remain open.')
    op('pcr','Amplify the selected 25-cycle branch',((f,R.STRUCTURAL),(r,R.STRUCTURAL),
       (pol,R.CATALYST),(nt,R.STRUCTURAL),(programme,R.CONDITION)),
       kind=S.PCR, product='Amplified miCLIP library population', state=amplified,
       geometry=PCRGeometry.unavailable(x.state,reason='The opened reference uses the cited iCLIP handle. Actual miCLIP primer orders, occupied contacts and full products remain open.'))
    g.declare_reviewed_scope((
        'rt_primer', 'rt_supplies', 'rt_inventory', 'rt', 'cdna_size_conditions', 'cdna_size',
        'circligase', 'circle_conditions', 'circle', 'bamhi_oligo', 'bamhi_anneal', 'bamhi',
        'bamhi_conditions', 'bamhi_cut', pcrsup.id, 'pcr_components', programme.id, 'pcr',
    ), pcr_scope)
    split('gel_qc','ActualsourcepostPCRgel/EtBranalyticalallocation; amountunassigned',qc=True)
    run_source = 'Published miCLIP Supplementary Experimental Procedures (mmc9), miCLIP'
    device = g.input('ga2', 'Illumina GA2', K.CONDITION, source=run_source)
    lib = g.product('library', 'NSUN2 miCLIP library at sequencing submission', K.LIBRARY,
                    state=x.state)
    g.react('load', 'Submit the retained library to the GA2', S.GENERIC,
            ((x, R.TEMPLATE), (device, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((device.id, 'load', lib.id), run_source)
    g.sequence(lib,SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Extract the N5 molecular barcode, align the RNA-derived sequence and identify tRNA stops.'},
        deposited_reads=(DepositedReadLayout('SRR747665', (('Read 1', 50),), DEPOSITED_RUN),),
        limitation='The 2013 workflow reports five random UMI bases and the GA2 platform. '
                   'The matched archive has a single fixed 50-base read. Native primer landings, '
                   'instrument cycles and the full original RT order remain unresolved.'))
    g.add_source_item(SourceItem('version_boundary','2013Methods158/mmc9five-random cDNA tracing; cited2010publishedSI2098–2121three-random+two-experiment.', 'Differentmethodversions, no publication-errorclaim or silentthree-for-five replacement; wholepredecessorprimer/catalystrecipesnotinherited.'))
    g.add_source_item(SourceItem('chemical_scope','Main86/Fig1: Cys321attacksRNAcytosinering; C271Aimpairsrelease; noUV.', 'Qualitative protein/peptide–RNAclassonly; Ala271isnotdeclarednucleophile, peptideisnotnucleotide, preciseatoms/methylationoccupancyunassembled.'))
    g.declare_reviewed_scope((
        'cells', 'expression_construct', 'transfection', 'lysis_buffer', 'lyse', 'dnase', 'rnase',
        'nuclease', 'clear', 'clear_conditions', 'beads', 'myc_antibody', 'ip', 'wash',
        'wash_conditions', 'pnk3', 'pnk3_conditions', 'dephos3', 'linker', 'rna_ligase',
        'linker_ligate', 'pnk5', 'radio_atp', 'label5', 'elute', 'gel_membrane',
        'gel_membrane_conditions', 'proteinase', 'proteinase_k', 'urea', 'gel_qc',
    ), 'Published Supplemental Experimental Procedures (mmc9), miCLIP, text lines 594-611, and '
       'Figure S1 legend lines 720-724 (RNase I dilution; ethidium-stained post-PCR gel), '
       'reviewed 2026-12-20. Exact linker order and reagent amounts are not printed.')
    g.cover_source_item(SourceCoverage('version_boundary', 'modelled', 'rt_primer', reason=(
        'Reviewed 2026-12-20: mmc9 miCLIP Methods state the library was made "as described '
        'previously (König et al., 2010)" with a 5-nucleotide random barcode. The RT primer '
        'declares the 2013 five random bases; the fixed handle and cut oligo follow the '
        'delegated 2010 supplement as a labelled inference. The 2010 3+2 barcode is a different '
        'version, not a publication error.')))
    g.cover_source_item(SourceCoverage('chemical_scope', 'modelled', 'express_trap', reason=(
        'Reviewed 2026-12-20 against main text line 86 and Figure 1: the trapped product is '
        'modelled as a qualitative Cys321-cytosine covalent class retained through proteolysis; '
        'exact atoms and methylation occupancy are stated as open.')))
    g.annotate(SourceDiscrepancy(
        'proteinase', 'Urea concentration for RNA recovery',
        (SourceClaim('Published Supplemental Experimental Procedures (mmc9), miCLIP',
                     'RNA recovered with Proteinase K and 3.5 M urea.'),
         SourceClaim('Author-deposited GEO sample GSM1084150, extraction protocol',
                     '7 M urea; the record also lists TruSeq mRNA library preparation.')),
        'The model follows the published 3.5 M urea and the custom circularization/BamHI route.',
        'The published Methods are the version of record for the miCLIP preparation. The GEO '
        'extraction field also carries Trizol/oligo-dT and TruSeq mRNA lines that appear to '
        'describe the study\'s separate mRNA-sequencing libraries. The delegated iCLIP procedure '
        '(König et al. 2010, Supplementary Methods) adds 130 µl of a PK/7 M urea stock to a 200 µl '
        'proteinase K digest, so the deposited 7 M may name a stock rather than a final concentration.',
        'Which concentration was actually used for the deposited replicate is not resolved.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    p=sources_root()/HERE.parent.name/'j.celrep.2013.06.029_PMC3730056.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.celrep.2013.06.029')):
        text=p.read_text();c('Sourcefive-randomcDNAtracing','5-nucleotide random barcode to enable tracing of individual cDNAs'in text,True);c('Sourcecatalytic321','cysteine 321 of NSun2'in text,True);c('SourcenoUV','without UV crosslinking'in text,True)
    try:TrappedClass(attacking_cysteine=271);bad=False
    except ValueError:bad=True
    c('Rejectmutantpositionasattackingcysteine',bad,True)
    c('Proteolysisretainstrappedlink',TrappedClass().proteolyze().descriptor()['covalent_connection_retained'],True)
    c('Peptideisnotnucleotide',TrappedClass().proteolyze().descriptor()['protein_is_nucleotide'],False)
    c('RTusesfive-randomdeclaration',g.materials['rt_primer'].chemical_state['barcode_random_bases'],5)
    c('Laterlabelingdoesnotreplace3processing',g.steps['label5'].inputs[0].material,'linker_ligate_product')
    c('RTusespeptiderecovery',g.steps['rt'].inputs[0].material,'proteinase_product')
    c('BamHIafterannealing',g.steps['bamhi_cut'].inputs[0].material,'bamhi_anneal_product')
    c('KnownPCRprimersfromactualinventory',g.producer_of('pcr_f').id,'pcr_components')
    c('QCalicannotsequence',g.terminals['gel_qc_used'].disposition,Disposition.QC)
    c('The same N5 feature survives the conditional circle opening and library amplification',
      tuple(next(part.feature.id for part in g.materials[material].state.strands[name].segs if part.feature)
            for material, name in (('rt_product', 'primer-bearing cDNA'), ('bamhi_cut_product', 'cDNA'),
                                   ('library', 'top'))),
      ('nsun2_miclip.umi',) * 3)
    c('Selected route is publishable after source review',g.publication_problems(),[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
