"""Source-scoped partial iCLIP model; intentionally not a publishable library."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import WorkflowSection,assemble_page
from page import head,info
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, revcomp, feature, panel,MolecularState,Workflow,workflow_panel,complement_segments
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (ProtocolGraph, MaterialKind, InputRole, StepKind,
                            Terminal, Disposition, MolecularRelation, SequencingPlan, DetailView, AnnotationSlot)
from circular import circularize_ssdna, CircularizationGeometry
from illumina import TRUSEQ_P5_FULL, PE_PCR_PRIMER_2,P5,P7

SOURCE = 'König et al. 2010 doi:10.1038/nsmb.1838, publisher Supplementary Methods pp1–4'
L3_WRITTEN = '5′-phosphate-UGAGAUCGGAAGAGCGGTTCAG-3′-Puromycin'
L3 = 'UGAGAUCGGAAGAGCGGTTCAG'
RT_PRIMERS = ('NNNCAAGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC',
              'NNNGAAGATCGGAAGAGCGTCGTGGATCCTGAACCGC',
              'NNNTGAGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC')
LINEARIZATION_PRIMER = 'GTTCAGGATCCACGACGCTCTTCAAAA'
PCR_PRIMERS = (PE_PCR_PRIMER_2, TRUSEQ_P5_FULL)
R1_REFERENCE = sp.TRUSEQ['R1']
BOUNDARY = ('Actual occupied BamHI/PCR products remain unassembled. '
            'Conditional designed-site opening and source-primer end references are available; '
            'variant discrepancies and exact acquired sequencing-primer geometry remain deferred.')


def linear_cdna():
    # The terminal nine bases pair L3 positions 12–20 (1-based); L3's terminal AG remains beyond the paired interval.
    complement = revcomp(L3.replace('U', 'T'))
    assert RT_PRIMERS[0][-9:] == complement[2:11]
    return Construct([
        Segment('random barcode', 'NNN', 'umi', placeholder=True,
                feature=feature('iclip_umi', 'umi', 'random')),
        Segment('experiment CA', 'CA', 'cbc',
                feature=feature('iclip_replicate', 'sample_index', 'fixed')),
        Segment('inverted PCR handles and BamHI site', RT_PRIMERS[0][5:-9]),
        Segment('RT landing suffix', RT_PRIMERS[0][-9:]),
        Segment('copied L3 upstream', revcomp(L3[:11].replace('U', 'T')),inferred=True),
        Segment('RNA copy to crosslink stop', '[variable cDNA]', placeholder=True,inferred=True),
    ], name='replicate-1 single-stranded cDNA; 5′ phosphate retained')



def l3_scene():
    sc = Scene()
    sc.strand('RNA adapter', [Segment('L3', L3)], label='L3',
              mod5='phosphate', mod3='Puromycin')
    sc.ligation_end('RNA adapter', 'L3', kind='single-strand',
                    polarity='5-prime', owner='adapter')
    return sc



def rt_binding():
    """Source nonterminal9nt landing; adapter terminalAG is retained."""
    dna=linear_cdna();foot=RT_PRIMERS[0][-9:];rc=revcomp(foot)
    start=L3.replace('U','T').find(rc)
    if start<0:raise ValueError('Printed RT primer lacks its expected adapter interval')
    sc=Scene();sc.strand('rna',[role('protein-crosslinked RNA',inferred=True),
        Segment('L3 upstream',L3[:start]),Segment('L3 binding site',L3[start:start+len(rc)]),
        Segment('L3 outer end',L3[start+len(rc):])],mod3='Puromycin',label='INFERRED — source RNA–L3 context')
    sc.anneal('primer',list(dna)[:4],to='rna',pair=('RT landing suffix','L3 binding site'),
              mod5='P',label='Source replicate1 RT primer')
    return sc


def opening_reference():
    """Rotate at source-designed BamHI G^GATCC, retaining every segment.

    Source recipe supplies BamHI; the standard cut comes from the repository's
    pinned restriction_enzymes.json BamHI row (GGATCC, offsets1/5). Other sites in
    unassigned captured RNA could also be cut; this is a conditional single-opening
    reference, not a prediction of all products or source disclosure of an insert.
    """
    from dataclasses import replace
    src=linear_cdna();pieces=list(src);middle=pieces[2]
    site=RT_PRIMERS[0].find('GGATCC')
    if site<0 or RT_PRIMERS[0].count('GGATCC')!=1:raise ValueError('Selected source RT primer needs its designed BamHI site')
    cut=site+1;within=cut-len(pieces[0])-len(pieces[1])
    left=replace(middle,name='BamHI left arm',top=middle.top[:within],inferred=True)
    right=replace(middle,name='BamHI right arm',top=middle.top[within:],inferred=True)
    result=Construct([right,*pieces[3:],*pieces[:2],left],name='INFERRED — single-opening cDNA reference')
    if result.top()!=src.top()[cut:]+src.top()[:cut]:raise ValueError('Opening must rotate, not remove or duplicate circle bases')
    return result


def opened_cdna_scene():
    opened = Scene()
    opened.strand('opened', list(opening_reference()), mod5='P', mod3='OH',
                  label='INFERRED — designed-site single-opening reference')
    return opened


def bamhi_binding():
    rc=revcomp(LINEARIZATION_PRIMER[:-4]);r=RT_PRIMERS[0];start=r.find(rc)
    if start<0 or LINEARIZATION_PRIMER[-4:]!='AAAA':raise ValueError('Source linearizer23nt core/AAAA tail mismatch')
    sc=Scene();sc.strand('window',[*list(linear_cdna())[:2],Segment('RT prefix',r[5:start]),
        Segment('BamHI duplex site',rc),Segment('RT downstream',r[start+len(rc):])],
        label='Source RT-primer window; part of circular cDNA')
    sc.anneal('opener',[Segment('23nt linearizer core',LINEARIZATION_PRIMER[:-4]),Segment('unpaired3prime tail',LINEARIZATION_PRIMER[-4:])],
              to='window',pair=('23nt linearizer core','BamHI duplex site'),unpaired=('unpaired3prime tail',),
              label='Source BamHI-site oligo; no extension assigned')
    sc.mark('window','BamHI duplex site','BamHI GGATCC is within this paired core')
    return sc


def initial_pcr_copies():
    first = PrimerExtension(
        opening_reference(),
        Construct([Segment('PE P5', PCR_PRIMERS[1])], name='Source PE P5 primer'),
        19, 'The P5 primer pairs on the selected single-strand opening reference.',
        template_mod3='OH',
    )
    second = PrimerExtension(
        first.product('P5 extension product'),
        Construct([Segment('PE P7', PCR_PRIMERS[0])], name='Source PE P7 primer'),
        20, 'The P7 primer pairs to the copied arm of the P5 extension.',
    )
    return first, second


def pcr_reference():
    src=opening_reference()
    geom=PCRGeometry.exact(src,PCRPrimer('source PE P7',PCR_PRIMERS[0],20),
        PCRPrimer('source PE P5',PCR_PRIMERS[1],19),
        statement='Conditional replicate1 cDNA reference opened only at designed BamHI site; actual internal RNA sites and occupied products unassembled.20nt/19nt inward source footprints checked.')
    # The forward foot ends two bases before the L3-derived interval ends.
    dna=list(linear_cdna());residual=dna[4].top[-2:]
    f= [Segment('P7',P7,'p7',inferred=True),Segment('old PE P7 primer arm',PCR_PRIMERS[0][len(P7):],'r2',inferred=True)]
    rparts=[Segment('P5',P5,'p5',inferred=True),Segment('P5 read1 primer arm',PCR_PRIMERS[1][len(P5):],'r1',inferred=True)]
    product=Construct([*f,Segment('remaining copied L3',residual,inferred=True),dna[5],dna[0],dna[1],*complement_segments(rparts)],
                      name='INFERRED — replicate1 conditional PCR product')
    expected=geom.forward.sequence+src.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
    if product.top().upper()!=expected.upper():raise ValueError('iCLIP reference loses primer, identifier or template contribution')
    if {x.feature.id for x in product if x.feature}!={'iclip_umi','iclip_replicate'}:raise ValueError('iCLIP references must preserve both RT identifiers')
    return product,geom


def product_scene():
    con,_=pcr_reference()
    return Scene.duplex(list(con),unpaired=tuple(x.name+"'" for x in con if x.is_role_token()),label='INFERRED — conditional PCR-library reference')


def walkthrough(graph):
    initial=Scene();initial.strand('rna',[role('RNaseI-trimmed hnRNPC-bound RNA on beads')],label='Source post-IP material')
    w=Workflow(MolecularState('0 · Post-IP hnRNP-C/RNA complexes',tuple(initial.rows())),track_graph=False)
    def add(action,rows,name,note):w.react(action,rows,name=name,note=note)
    materials = graph.materials
    add('1 · Dephosphorylate RNA and ligate the blocked L3 adapter',l3_scene().rows(),
        'Source5′phosphate donor; protein-bound RNA3′OH acceptor class',
        'SAP37°C10min, high-salt/PNK/ligase-buffer washes, then source RNA ligase16°C overnight. L3 retains its printed mixedU/T ordering and3′Puromycin block; the adapter5′phosphate joins RNA3′OH. Protein crosslink, RNA sequence and complete ligated occupancy remain unassembled; no full RNA polymer sugar assignment is inferred from a name.')
    add('2 · Select protein–RNA bands and release peptide-bearing RNA',rt_binding().rows(),
        'INFERRED — RNA–L3 context and source RT-primer footprint',
        'Release in NuPAGE buffer70°C5min, gel electrophoresis/nitrocellulose/film, choose two source membrane fractions above40kDa. Each receives ProteinaseK55°C30min then PK/urea repeat, phenol/CHCl3 extraction and ethanol recovery. The selected replicate1 RT primer has3random bases plus CA experiment code and5′phosphate. Its terminal9nt binds an internal L3 interval, leaving the printed outerAG beyond that binding site; no terminal22nt perfect match is fabricated.')
    add('3 · SSIII extends to the protein crosslink stop',_linear_scene(materials['rt_hybrid'].state).rows(),
        'INFERRED — source primer-derived linear cDNA reference',
        'RNA/primer/dNTP annealing70°C5min then42°C. SSIII42°C10min,50°C40min,55°C20min; hold4°C. The cDNA retains the complete RT primer, copies the upstream L3 interval and the captured, sample-specific RNA sequence up to the crosslink stop. The focused cDNA reference does not establish exact peptide occupancy or quantitative truncation. Printed source volume inconsistencies remain stated below.')
    add('4 · Digest RNA, then physically recover and size-select cDNA',materials['rnase_mixture'].state.rows(),
        'INFERRED — selected cDNA class; digestion and purification are separate',
        '95°C2min then RNaseA37°C20min produces RNA fragments; ethanol recovery follows.6%TBE-urea gel selects100–175nt and175–350nt classes, recovered separately. No degradation fragment is silently removed before cleanup. This reference selects one class; the other fraction and residual material remain separate in the preparation graph.')
    add('5 · CircLigase closes the cDNA3′OH to its original5′P',materials['cdna_circle'].state,
        'INFERRED — circular reference conserves the complete RT primer and RNA copy',
        'CircLigaseII0.75µl with source buffer/MnCl2,60°C1h. Closure joins the RNA-copy end to the random-barcode end, bringing primer regions around a new circular junction. It does not delete the barcode or replace the RT primer with a modern iCLIP2 oligo. Closure yield and exact captured RNA sequence remain unassigned.')
    add('6 · Anneal the BamHI-site oligo to the circular RT handle',materials['exposed_circle'].state.rows(),
        'Known local duplex reference; rest of circle outside this window',
        'Add source linearizer and FastDigest buffer.95°C2min then70steps starting95°C1min with1°C reduction per cycle. The source linearizer has a23nt complementary core and an unpaired3′AAAA tail. That tail is retained; this is a restriction-site helper, not a polymerase primer extension step.')
    add('7 · BamHI reopens the circle at its designed GGATCC site',
        materials['opened_precipitation_retained'].state.rows(),
        'INFERRED — rotated strand reference; additional genomic sites unassembled',
        'FastDigest BamHI3µl,37°C30min, then source ethanol recovery. Standard BamHI G^GATCC cut offsets1/5 come from the repository pinned restriction catalogue. Opening at that site rotates the same cDNA sequence, retaining both identifiers. Additional BamHI sites in the unknown captured RNA could produce other products; this conditional reference does not assume their universal absence. Complete short-opener cut fragments remain unassembled.')
    add('8 · Add source paired-end PCR primers and amplify',materials['pcr_product'].state.rows(),
        'INFERRED — source-compatible two-ended PCR reference',
        'One0.3µl paired-end primer mix plus10µl2×Immomix.95°C10min;35cycles95°C10s/65°C10s/72°C20s;72°C3min. On this reference source P7 primer has a20nt inward foot and P5 a19nt opposite foot;5′flowcell/read-primer portions begin as overhangs. Source primer/template contributions and preservation of the random barcode/CA identifier are checked. Actual complete occupied library products remain unassembled in the preparation graph.')
    add('9 · Desalt and sequence a selected library contribution',materials['g25_desalt_retained'].state.rows(),
        'INFERRED — same prepared DNA reference; acquisition boundaries retained',
        'Pre-spin the resuspended Microspin G-25 column before applying PCR products. Recover the library from the separate elution spin, then select the loading contribution. The source reports three replicates pooled in one GA2 lane with54nt reads. Calling the PCR primers paired-end does not establish acquiredRead2. The source does not name the loaded sequencing primer; the P5 PCR primer carries the standard Illumina Read 1 primer site, used here as the inferred contact. No index read is reported, and the archived runs hold only the 54-base read; the inline random3/experiment2 are the only identifiers. The replicate-2 RT arm length and printed volumes remain source limits.')
    return w


def _linear_scene(construct):
    sc=Scene();sc.strand('cdna',list(construct),mod5='P',mod3='OH',label='INFERRED — selected linear cDNA reference');return sc

def protocol_graph():
    """Selected replicate-1 post-IP preparation; unknown products stay explicit."""
    K,R,S=MaterialKind,InputRole,StepKind
    g=ProtocolGraph('iCLIP — replicate-1 source preparation',authority=SOURCE,representation='published_instance')
    def state(label):return Construct([Segment(label,'[unassembled occupied molecular state]',placeholder=True,inferred=True)],name=label)
    def condition(i,label):return g.input(i,label,K.CONDITION)
    def clean(i,x,label,carrier=None,*,retained_state=None):
        c=condition(i+'_conditions',label)
        y=g.product(i+'_retained','Retained '+label,K.MOLECULAR,
                    state=x.state if retained_state is None else retained_state)
        w=g.product(i+'_removed','Physically separated recovery rejects; composition unassigned',K.WASTE)
        ports=[(x,R.TEMPLATE),(c,R.CONDITION)]
        if carrier:ports.append((carrier,R.STRUCTURAL))
        g.react(i,label,S.CLEANUP,ports,(y,w));g.discard(w,'Source physical fractionation; no exact recovery/purity implied.')
        return y
    def split(i,x,label,kind=K.MOLECULAR):
        y=g.product(i+'_selected',label,kind,state=x.state)
        z=g.product(i+'_remaining','Untransferred/other actual source fraction; amount/future use unassembled',x.kind,state=x.state)
        g.react(i,label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.mark_terminal(Terminal(z.id,Disposition.UNRESOLVED,'Outside selected source contribution; not silently discarded.'))
        return y
    rna=g.input('bound_rna','Actual post-IP RNase-I-trimmed hnRNP-C/RNA on Dynabeads; upstream UV/IP outside selected graph',K.MOLECULAR,primary=True,state=state('protein-bound source RNA'))
    sap=g.input('sap','Shrimp alkaline phosphatase0.1µl;37C10min',K.CATALYST)
    rna_region = Segment('Protein-associated RNA', 'N' * 24, placeholder=True,
                         note='Schematic span; native occupied sequence is unknown')
    reactive = Scene()
    reactive.strand('RNA substrate', [rna_region], label='Selected RNA with 3′ hydroxyl',
                    mod3='OH')
    reactive.ligation_end('RNA substrate', rna_region.name, kind='single-strand',
                          polarity='3-prime', owner='substrate')
    oh=g.product('rna_3oh','Protein-associated RNA3OH target class',K.MOLECULAR,state=reactive)
    g.react('dephosphorylate','Remove RNA3prime phosphate',S.DEPHOSPHORYLATION,((rna,R.TEMPLATE),(sap,R.CATALYST)),(oh,))
    oh=clean('preligation_washes',oh,'2high-salt/PNK/RNA-ligase-buffer bead washes')
    l3=g.input('l3',L3_WRITTEN,K.ADAPTER,state=l3_scene(),chemical_state={'5prime':'phosphate','3prime':'Puromycin','sugars':'mixed U/T notation retained; complete sugar partition unassigned'})
    ligase=g.input('rna_ligase','Source RNA ligase0.25µl;15µlL3mix,16Covernight',K.CATALYST)
    donor = l3.state.strands['RNA adapter']
    joint = Scene()
    joint.strand('RNA–L3', [*oh.state.strands['RNA substrate'].segs, *donor.segs],
                 mod3=donor.mod3, label='Selected local ligation product')
    joint.junction('RNA–L3', rna_region.name, donor.segs[0].name,
                   'RNA 3′ hydroxyl to L3 5′ phosphate')
    ligated = g.product('ligated_rna', 'Protein-bound RNA–L3 with adapter 3′ puromycin retained',
                        K.MOLECULAR, state=joint)
    g.react('ligate_l3', 'Ligate L3 5′ phosphate to the RNA 3′ hydroxyl', S.LIGATION,
            ((oh,R.TEMPLATE),(l3,R.STRUCTURAL),(ligase,R.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', oh.state, l3.state,
                statement='The source describes this local join with distal puromycin retained. '
                          'Full RNA sequence, occupied fraction and reaction companions remain open.'))
    release=condition('bead_release_buffer','Source5µlNuPAGEbuffer,70C5min; collect magnetic eluate')
    released=g.product('released_complex','Actual released protein–RNA–L3 complexes',K.MOLECULAR,state=ligated.state)
    beads=g.product('bead_release_residual','Residual original bead-associated material; recovery unquantified',K.MOLECULAR)
    g.react('release_complex','Collect heat/sample-buffer eluate from beads',S.EXTRACTION,((ligated,R.TEMPLATE),(release,R.CONDITION)),(released,beads));g.mark_terminal(Terminal(beads.id,Disposition.UNRESOLVED,'Source collects eluate; residual bead material unquantified.'))
    membrane=clean('gel_membrane',released,'NuPAGE→nitrocellulose/film→actual two selected membrane bands')
    selected=split('membrane_fraction',membrane,'One actual selected membrane size fraction; other selected fraction retained separately')
    pk=g.input('proteinase_k','Source200µl2mg/mlPK55C30min then130µlPK/7Murea repeat; exact enzyme carryover unassigned',K.CATALYST)
    recovered=g.product('recovered_rna','Peptide-bearing RNA–L3 after two source PK treatments',K.MOLECULAR,state=selected.state)
    g.react('recover_rna','ProteinaseK then PK/urea on selected membrane fragment',S.DEPROTEINIZATION,((selected,R.TEMPLATE),(pk,R.CATALYST)),(recovered,))
    aqueous=clean('phenol_extract',recovered,'Source phenol/CHCl3 phase extraction; aqueous fraction recovered')
    aq450=split('aqueous450',aqueous,'Source450µl aqueous transfer before recentrifugation')
    aq400=split('aqueous400',aq450,'Source400µl supernatant transfer after recentrifugation')
    blue=g.input('rna_glycoblue','Source0.5µlGlycoBlue molecular carrier',K.MOLECULAR)
    recovered=clean('rna_precipitation',aq400,'Source acetate/ethanol precipitation and80percent wash;12µlresuspension',blue)
    primer=g.input('rt_primer','Replicate-1 5P RTprimer;1µl2pmol/µl',K.OLIGO,state=Construct(list(linear_cdna())[:4]),chemical_state={'5prime':'phosphate'})
    nt=g.input('rt_nucleotides','Published literal1 ml10mM dNTP mix; unit applicability unresolved, no silentµlrepair',K.MOLECULAR)
    annealed=g.product('annealed_rna','RNA template component in annealed same-tube mixture',K.MOLECULAR,state=recovered.state)
    retained=g.product('retained_rt_primer','Same-tube retained RTprimer component, not new free addition',K.OLIGO,state=primer.state)
    retained_nt=g.product('retained_rt_nucleotides','Same-tube nucleotide component; no second addition',K.MOLECULAR)
    g.react('anneal_rt','RNA+RTprimer+dNTP70C5min then42C',S.HYBRIDIZATION,((recovered,R.TEMPLATE),(primer,R.STRUCTURAL),(nt,R.STRUCTURAL)),(annealed,retained,retained_nt))
    rt=g.input('superscript_iii','Source RTmix:5µl5xbuffer+1µlDTT+0.5µlSSIII+0.5µlRNasin; sourcecalls6µl although components sum7µl',K.CATALYST)
    cdna=g.product('rt_hybrid','INFERRED — source primer-derived cDNA plus RNA template/RT mixture',K.MOLECULAR,state=linear_cdna(),inferred=True)
    g.react('reverse_transcribe','INFERRED — SSIII42/50/55C; occupied adapter landing/copy derived, not established product yield',S.REVERSE_TRANSCRIPTION,((annealed,R.TEMPLATE),(retained,R.STRUCTURAL),(retained_nt,R.STRUCTURAL),(rt,R.CATALYST)),(cdna,))
    digestion_source = 'Published iCLIP Supplementary Methods p. 3, RT and RNA removal'
    denature_heat = condition('rt_hybrid_heat', '95 °C for 2 minutes before RNA removal')
    denatured = g.product('heated_rt_hybrid', 'Heat-denatured reverse-transcription mixture',
                           K.MOLECULAR, state=cdna.state)
    g.react('heat_rt_hybrid', 'Heat the cDNA–RNA mixture before adding RNase A',
            S.THERMAL_TREATMENT, ((cdna,R.TEMPLATE),(denature_heat,R.CONDITION)), (denatured,),
            source=digestion_source)
    rnase = g.input('rnase_a', 'Source RNase A, 1 µL; incubate at 37 °C for 20 minutes',
                    K.CATALYST)
    digestion_view = _linear_scene(denatured.state)
    digestion_view.strand('digested RNA', [
        Segment('RNA digestion products and possible residual template', '[RNA]', placeholder=True),
    ], label='Separate RNA-derived material before precipitation')
    digested = g.product('rnase_mixture', 'cDNA and RNA digestion products before physical recovery',
                         K.MOLECULAR, state=digestion_view, inferred=True)
    g.react('remove_rna', 'Digest RNA with RNase A', S.DIGESTION,
            ((denatured,R.TEMPLATE),(rnase,R.CATALYST)), (digested,), source=digestion_source)
    g.declare_reviewed_scope((denature_heat.id, 'heat_rt_hybrid'), digestion_source)
    blue2=g.input('cdna_glycoblue','Source0.5µlGlycoBlue for cDNA precipitation',K.MOLECULAR)
    recovered=clean('cdna_precipitation',digested,'TE/acetate/ethanol precipitation;6µlresuspension',
                    blue2, retained_state=denatured.state)
    gel=clean('cdna_size_gel',recovered,'6percentTBEurea gel;100–175nt and175–350nt selected classes')
    sized = g.product('cdna_size_fraction_selected', 'Excised L2 gel slice (100–175 nt cDNA)',
                      K.MOLECULAR, state=gel.state)
    upper = g.product('cdna_size_fraction_remaining', 'Excised H2 gel slice (175–350 nt cDNA)',
                      K.MOLECULAR, state=gel.state)
    g.react('cdna_size_fraction', 'Excise the two reported cDNA size fractions separately',
            S.SPLIT, ((gel, R.TEMPLATE),), (sized, upper), changes_molecule=False)
    g.mark_terminal(Terminal(upper.id, Disposition.UNRESOLVED,
                             'The source also recovers and processes H2 separately. The displayed route follows L2.'))
    glycogen=g.input('gel_glycogen','Source0.5µlglycogen recovery carrier',K.MOLECULAR)
    gel_source = SOURCE + ' Supplementary Methods, cDNA size selection and recovery, pp. 3–4.'
    crushed = condition('gel_crush_buffer', 'Published literal 400 ml TE for gel crush; unit unresolved')
    gel_slurry = g.product('l2_gel_extract', 'L2 gel slurry after crush and incubation',
                           K.MOLECULAR, state=sized.state)
    g.react('crush_l2_gel', 'Crush and incubate the selected L2 gel slice in TE',
            S.GENERIC, ((sized,R.TEMPLATE),(crushed,R.CONDITION)), (gel_slurry,),
            changes_molecule=False, source=gel_source)
    spinx = g.input('gel_spinx', 'Prepared SpinX column with glass-wool prefilters', K.SELECTION)
    eluate = g.product('l2_spinx_filtrate', 'L2 cDNA-bearing filtrate', K.MOLECULAR, state=gel_slurry.state)
    solids = g.product('l2_spinx_reject', 'Residual gel and filter material', K.WASTE)
    g.react('clear_l2_extract', 'Transfer the supernatant and recover the SpinX filtrate',
            S.EXTRACTION, ((gel_slurry,R.TEMPLATE),(spinx,R.SELECTION)), (eluate,solids),
            changes_molecule=False, source=gel_source)
    g.discard(solids, 'Excluded from the liquid that enters cDNA precipitation.')
    cdna=clean('gel_recovery',eluate,'Precipitate recovered filtrate and resuspend L2 cDNA in 12µL',glycogen)
    g.declare_reviewed_scope((crushed.id, 'crush_l2_gel', spinx.id, 'clear_l2_extract'), gel_source)
    lig2=g.input('circligase','Source0.75µlCircLigaseII+MnCl2;60C1h',K.CATALYST)
    closed=circularize_ssdna(cdna.state,five_prime_phosphate=True)
    circle=g.product('cdna_circle','INFERRED — replicate-1 cDNA circle; complete primer retained',K.MOLECULAR,state=tuple(closed.rows()),chemical_state=closed,inferred=True)
    g.react('circularize','INFERRED — intramolecular source cDNA closure',S.CIRCULARIZATION,((cdna,R.TEMPLATE),(lig2,R.CATALYST)),(circle,),geometry=CircularizationGeometry.known('single-strand intramolecular ligation',statement='Published5Pprimer/CircLigaseII; unassigned captured RNA and efficiency.'),relations=(MolecularRelation.CIRCLE_CLOSURE,))
    opener=g.input('linearization_primer','Source BamHI-site annealing oligo;1µl10µM',K.OLIGO,state=Construct([Segment('linearization primer',LINEARIZATION_PRIMER)]))
    exposed=g.product('exposed_circle','Circle with annealed BamHI-site oligo; native occupancy unassigned',K.MOLECULAR,state=bamhi_binding(),inferred=True)
    retained_opener=g.product('carried_linearization_primer','Linearization oligo retained in the annealed preparation',
                              K.OLIGO,state=opener.state)
    g.react('anneal_bamhi','95C then70steps reducing1C per cycle; expose source BamHI site',
            S.HYBRIDIZATION,((circle,R.TEMPLATE),(opener,R.STRUCTURAL)),(exposed,retained_opener))
    bamhi=g.input('bamhi','Source3µlFastDigestBamHI37C30min',K.CATALYST)
    opened=g.product('opened_cdna','BamHI-linearized cDNA class; native products remain open',
                     K.MOLECULAR,state=opened_cdna_scene(),inferred=True)
    g.react('linearize','Source BamHI reopening in the retained annealed mixture',S.DIGESTION,
            ((exposed,R.TEMPLATE),(retained_opener,R.STRUCTURAL),(bamhi,R.CATALYST)),(opened,),
            source=SOURCE + ' Supplementary Methods, pp. 3–4.')
    blue3=g.input('opened_glycoblue','Source0.5µlGlycoBlue molecular carrier',K.MOLECULAR)
    opened=clean('opened_precipitation',opened,'Source acetate/ethanol recovery;9µlresuspension',blue3)
    supply=g.input('pcr_primer_mix','Actual source0.3µlpaired-end primer mix;10µM each',K.MOLECULAR)
    f=g.product('pcr_forward','Known source PCR primerP5 component',K.OLIGO,state=Construct([Segment('P5PCR',PCR_PRIMERS[1])]))
    r=g.product('pcr_reverse','Known source PCR primerP7 component',K.OLIGO,state=Construct([Segment('P7PCR',PCR_PRIMERS[0])]))
    g.react('pcr_primer_components','Inventory of one actual primer-mix addition',S.GENERIC,((supply,R.TEMPLATE),),(f,r),changes_molecule=False)
    mix=g.input('immomix','Source10µl2xImmomix prepared reaction stock',K.MOLECULAR)
    enz=g.product('pcr_enzyme','Copresent Immomix polymerizing catalyst class',K.CATALYST)
    nts=g.product('pcr_nucleotides','Copresent Immomix nucleotide class; composition unassigned',K.MOLECULAR)
    buf=g.product('pcr_buffer','Copresent Immomix buffer class',K.CONDITION)
    g.react('immomix_components','Inventory decomposition of one actual Immomix addition',S.GENERIC,((mix,R.TEMPLATE),),(enz,nts,buf),changes_molecule=False)
    amp = g.product('pcr_product', 'PCR mixture with a conditional amplified library duplex',
                    K.MOLECULAR, state=product_scene(), inferred=True)
    first_copy, second_copy = initial_pcr_copies()
    g.react('pcr', 'INFERRED — amplify the representative library class for 35 cycles',
            S.PCR, ((opened, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (nts, R.STRUCTURAL), (enz, R.CATALYST), (buf, R.CONDITION)),
            (amp,), geometry=StrandPCRGeometry(
                opened.state,
                (PCRStrandContact('opened', f.id, first_copy.primer, first_copy.anneal_nt),),
                'The published P5 primer has a local contact on the retained representative '
                'strand if it was reopened at the designed BamHI site. Other recovered '
                'molecules and the complete PCR product population remain unresolved.'))
    g.annotate(DetailView('pcr', 'INFERRED — P7 on the new P5 daughter',
                          second_copy.statement, state=second_copy.rows()))

    g25_stock = g.input('g25_column', 'Source Microspin G-25 spin column', K.MOLECULAR)
    prepared_column = g.product('g25_prepared_column', 'Resuspended, drained G-25 column',
                                K.SELECTION)
    prep_discard = g.product('g25_prep_liquid', 'Removed column preparation liquid', K.WASTE)
    prep_spin = g.input('g25_pre_spin', 'Source column pre-spin before loading DNA', K.CONDITION)
    g.react('prepare_g25', 'Resuspend and pre-spin the G-25 column before loading PCR products',
            S.CLEANUP, ((g25_stock, R.TEMPLATE), (prep_spin, R.CONDITION)),
            (prepared_column, prep_discard))
    g.discard(prep_discard, 'Column preparation liquid leaves before addition of the PCR mixture.')

    library = g.product('g25_desalt_retained', 'Desalted PCR products recovered in the eluate',
                        K.MOLECULAR, state=amp.state, inferred=True)
    column_remainder = g.product('g25_matrix', 'Spent column and non-recovered material', K.WASTE)
    elution_spin = g.input('g25_desalt_conditions', 'Source elution spin after PCR sample loading',
                           K.CONDITION)
    g.react('g25_desalt', 'Recover desalted library DNA from the loaded G-25 column',
            S.CLEANUP, ((amp, R.TEMPLATE), (prepared_column, R.SELECTION),
                        (elution_spin, R.CONDITION)), (library, column_remainder))
    g.discard(column_remainder, 'The eluate, rather than the spent column, feeds sequencing.')
    selected = split('loading', library, 'Selected sequencing contribution from hnRNP C replicate 1',
                     K.LIBRARY)
    lane_source = SOURCE + ' Supplementary Methods, High-throughput sequencing and mapping, pp. 4–5.'
    peers = g.input('peer_replicate_libraries', 'Independent hnRNP C libraries from replicates 2 and 3',
                    K.LIBRARY, source=lane_source)
    pooled = g.product('replicate_lane_pool', 'Three hnRNP C replicate contributions to one GA2 lane',
                       K.LIBRARY, state=selected.state)
    g.react('combine_replicate_libraries', 'Pool the three hnRNP C libraries for one GA2 lane',
            S.POOL, ((selected, R.TEMPLATE), (peers, R.TEMPLATE)), (pooled,),
            changes_molecule=False, source=lane_source)
    g.declare_reviewed_scope(('peer_replicate_libraries','combine_replicate_libraries',
                              'replicate_lane_pool'), lane_source)
    g.sequence(pooled, SequencingPlan(
        read_lengths={'Read 1': 54}, acquired_roles=('Read 1',),
        read_uses={'Read 1': 'extract_then_include'},
        limitation='The published GA2 lane contains the three hnRNP C replicates. The report '
                   'describes a 54-nt run and observed 2-nt experiment barcodes TG, TC and CA. The '
                   'conditional P5-side read geometry accounts for their orientation relative to the RT primer. '
                   'The representative duplex shows only the selected replicate’s insert and identifier. '
                   'The study experiment ERX006813 has three single-end archived runs, '
                   'all with uniform 54-base reads and no index read. The loaded primer is not named; the inferred contact is the standard Illumina Read 1 primer site carried by the P5 PCR primer.'))
    g.declare_reviewed_scope(SOURCE_INVENTORY,SOURCE)
    return g.require_publishable()

SOURCE_INVENTORY=('bound_rna','sap','dephosphorylate','preligation_washes_conditions','preligation_washes','l3','rna_ligase','ligate_l3','bead_release_buffer','release_complex','gel_membrane_conditions','gel_membrane','membrane_fraction','proteinase_k','recover_rna','phenol_extract_conditions','phenol_extract','aqueous450','aqueous400','rna_glycoblue','rna_precipitation_conditions','rna_precipitation','rt_primer','rt_nucleotides','anneal_rt','superscript_iii','reverse_transcribe','rnase_a','remove_rna','cdna_glycoblue','cdna_precipitation_conditions','cdna_precipitation','cdna_size_gel_conditions','cdna_size_gel','cdna_size_fraction','gel_glycogen','gel_recovery_conditions','gel_recovery','circligase','circularize','linearization_primer','anneal_bamhi','bamhi','linearize','opened_glycoblue','opened_precipitation_conditions','opened_precipitation','pcr_primer_mix','pcr_primer_components','immomix','immomix_components','pcr','g25_column','g25_pre_spin','prepare_g25','g25_desalt_conditions','g25_desalt','loading','loading_selected')


def library_walkthrough(graph):
    states = graph.materials
    rna = states['rna_precipitation_retained']
    workflow = Workflow(MolecularState('Recovered adaptor-bearing RNA', tuple(rna.state.rows())),
                        track_graph=False)
    workflow.react('INFERRED — copy RNA from the barcoded RT primer',
                   _linear_scene(states['rt_hybrid'].state).rows(),
                   name='cDNA with a random barcode and replicate identifier')
    workflow.react('Select and recover the L2 cDNA',
                   _linear_scene(states['gel_recovery_retained'].state).rows(),
                   name='Size-selected cDNA after RNA removal')
    workflow.react('INFERRED — circularize the selected cDNA', states['cdna_circle'].state,
                   name='Circular cDNA with both identifiers preserved')
    workflow.react('Anneal the opener and cut at the designed BamHI site',
                   states['opened_precipitation_retained'].state.rows(),
                   name='Recovered opened cDNA, conditional on the designed-site cut')
    workflow.react('INFERRED — amplify and recover the desalted library',
                   states['g25_desalt_retained'].state.rows(),
                   name='Representative library contribution to the sequenced lane')
    return workflow


def render_page():
    g=protocol_graph()
    plan = g.sequencing['replicate_lane_pool']
    return assemble_page(g,(head('iCLIP'),'<div class="wrap" data-protocol-complete="true"><h1>iCLIP</h1>',info('König et al. 2010, <a href="https://doi.org/10.1038/nsmb.1838">Nature Structural &amp; Molecular Biology</a>. Publisher Supplementary Methods governs this selected replicate-1 post-IP preparation.'),
    '<p>iCLIP recovers cDNA that stops at an RNA–protein crosslink. Circularization and reopening expose the PCR handles while preserving the inline identifiers.</p>',
    '<h2 id="sequencing-readout">Sequencing readout</h2>',
    sp.read_spec_table((sp.read_spec('Read 1', plan.read_lengths['Read 1'],
        'Inferred P5-side order: bases 1–2 identify the replicate, bases 3–5 are the random '
        'barcode, and the remaining insert reports the cDNA stop',
        plan.read_uses['Read 1']),),
        'Illumina GA2 single-end. In this read direction, the selected replicate’s CA primer code '
        'is read as TG. INFERRED — the source does not name the loaded primer; the standard Illumina Read 1 primer site on the P5 PCR primer is the contact shown. No index read is reported.'),
    '<p>The study calls the nucleotide immediately upstream of the aligned cDNA '
    'the crosslink site.</p>',
    '<p>The three hnRNP C replicates share one lane. The archive contains three 54-base '
    'single-end runs. The assignment of the selected replicate to an archived run remains open. '
    '<a href="https://www.ncbi.nlm.nih.gov/sra/ERX006813">ERX006813</a></p>',
    panel(g.materials['replicate_lane_pool'].state.rows(),
          caption='Inferred selected library in the pool. The P5-side reference enters beside '
                  'the replicate code and the random barcode before the cDNA stop.'),
    '<h2>How the crosslink stop reaches the library</h2>', workflow_panel(library_walkthrough(g)),
    '<details><summary>Source oligos, barcode orientation and adapter reference</summary>',
    '<p>The printed RT primer codes CA, GA and TG reverse-complement to the reported '
    'read-code set TG, TC and CA. The second printed RT primer still has a shorter arm.</p>',
    panel(l3_scene().rows(),caption='Source L3 retains its printed 5′ phosphate, mixed U/T and 3′ puromycin. The complete sugar partition is unassigned.'),
    '<p>Replicate-1 RT primer <seq>/5phos/'+RT_PRIMERS[0]+'</seq><br>Linearization primer <seq>'+LINEARIZATION_PRIMER+'</seq><br>PCR P7 <seq>'+PCR_PRIMERS[0]+'</seq><br>PCR P5 <seq>'+PCR_PRIMERS[1]+'</seq></p></details>',
    '<details><summary>Detailed selected material route and conditions</summary>',
    info('The printed RT and gel methods give 1 ml and 400 ml respectively, and the components '
         'of the stated 6 µl mix total 7 µl.'),
    workflow_panel(walkthrough(g)), AnnotationSlot.AFTER_WORKFLOW, '</details>',
    '<details><summary>Full selected workflow and unresolved molecular checks</summary>',WorkflowSection('Post-IP RNA → source cDNA circle → BamHI → library'),'</details>',
    '<p><a href="01_iclip.html">Source notes and limitations</a></p></div>'))

def selftest():
    from checks import Check
    c = Check()
    library, _ = pcr_reference()
    bamhi_binding();rt_binding()
    spans = sp.feature_spans(library, (R1_REFERENCE,), {'Read 1': 54})
    c('conditional Read 1 reaches the replicate code before the random barcode',
      tuple((span.feature.id, span.cycle_start, span.cycle_end) for span in spans),
      (('iclip_replicate', 1, 2), ('iclip_umi', 3, 5)))
    c('P5-side reference reads the selected CA-coded primer as TG',
      sp.locate(library, R1_REFERENCE).reads[:2], 'TG')
    c('ordered primer-code complements match the reported read-code set',
      {revcomp(primer[3:5]) for primer in RT_PRIMERS}, {'TG', 'TC', 'CA'})
    # Regression for the exact, non-terminal RT landing interval in the printed L3.
    expected = revcomp(L3.replace('U', 'T'))
    c('printed RT1 lands exactly within L3',
      RT_PRIMERS[0][-9:] == expected[2:11], True)
    c('source-supported selected preparation passes normal gate', protocol_graph().publication_problems(), [])
    g=protocol_graph()
    ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('BamHI consumes actual annealed circle','exposed_circle' in ports('linearize'),True)
    c('PCR consumes recovered actual opened product','opened_precipitation_retained' in ports('pcr'),True)
    c('RT has same-tube retained primer','retained_rt_primer' in ports('reverse_transcribe'),True)
    c('RT does not re-add external primer','rt_primer' in ports('reverse_transcribe'),False)
    c('RNA fragments persist until source physical cleanup',g.materials['rnase_mixture'].kind,MaterialKind.MOLECULAR)
    c('source nucleotide contribution retained','retained_rt_nucleotides' in ports('reverse_transcribe'),True)
    c('source labelled Immomix is one actual stock',ports('immomix_components'),('immomix',))
    c('other selected membrane fraction unresolved',g.terminals['membrane_fraction_remaining'].disposition,Disposition.UNRESOLVED)
    c('loading remainder unresolved',g.terminals['loading_remaining'].disposition,Disposition.UNRESOLVED)
    pcr_geometry = g.steps['pcr'].geometry
    c('PCR checks only P5 on the designed-site opened strand',
      (pcr_geometry.availability, tuple((contact.strand, contact.primer_id)
                                        for contact in pcr_geometry.contacts)),
      ('strand_contacts', (('opened', 'pcr_forward'),)))
    from checks import Source,have
    from storage import sources_root
    import re
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/'nsmb.1838_41594_2010_BFnsmb1838_MOESM21_ESM.pdf.txt','PublishedSupplementaryMethods15–17')
    if have(c,source,label='iCLIP publisher source oligos'):
        text=re.sub(r'\s+','',source.path.read_text())
        for name,seq in (('L3',L3),('RT1',RT_PRIMERS[0]),('linearization',LINEARIZATION_PRIMER),('PCRP7',PCR_PRIMERS[0]),('PCRP5',PCR_PRIMERS[1])):
            c('whole source '+name,seq in text,True)
    uncovered=protocol_graph();uncovered.input('unreviewed_extra','unreviewed source input',MaterialKind.CONDITION)
    c('new input not silently covered by curator inventory',any('source-inventory' in x and 'unreviewed_extra' in x for x in uncovered.publication_problems()),True)
    c.report()

if __name__ == '__main__':
    selftest()
