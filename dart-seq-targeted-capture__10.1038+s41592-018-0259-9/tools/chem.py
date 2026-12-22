"""Bounded, source-local molecular workflow; not a complete protocol review."""
from dataclasses import replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, MaterialKind as K,
                            InputRole as R, ProtocolGraph, SequencingPlan, StepKind as S,
                            Terminal, Disposition, SourceItem, SourceCoverage)
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
import illumina as il
import nextera as nx
import seqprimers as sp
from page import head, info
PAGE_FILE='chem.html'

def clean(g,key,material,label,selection,kind=K.MOLECULAR):
    sel=g.input(key+'_selection',selection,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=material.state,chemical_state=material.chemical_state)
    waste=g.product(key+'_waste','Separated material from '+key,K.WASTE)
    g.react(key,label,S.CLEANUP,((material,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Removed only at this source-described physical separation; recovery is not predicted')
    return kept

def aliquot(g,key,material,label):
    selected=g.product(key+'_selected',label,material.kind,state=material.state,chemical_state=material.chemical_state)
    remainder=g.product(key+'_remainder','Untransferred '+key+' material; further actual reactions/amounts unassembled',material.kind,state=material.state,chemical_state=material.chemical_state)
    g.react(key,label,S.SPLIT,((material,R.TEMPLATE),),(selected,remainder))
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'The source specifies an aliquot; remaining reaction material is not claimed discarded.'))
    return selected
from adapter_ligation import AdapterLigationGeometry
SOURCE='https://doi.org/10.1038/s41592-018-0259-9; exactpublishedMOESM3 DART-seqprotocol andTable1; associatedAMPMC6378878 context, no whole finalVOR/AMequivalence'
TITLE='DART-seq — targeted capture, published protocol/IgG interface'
ARCHIVE = DepositedReadLayout('SRR7064036', (('Read 1', 20), ('Read 2', 131)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR7064036')
IGG='GGGGAAGACCGATGGGCCCTTGGTGG'
SPLINT='CGGTCTTCCCCAAAAAAAAAAAA'

def ligation_scene():
    sc=Scene()
    sc.strand('bead',[Segment('terminal dT window','T'*12)],label='Terminal12T pairing window of bead oligo; upstream bead sequence omitted')
    sc.anneal('splint',[Segment('primer arm',SPLINT[:-12]),Segment('A arm',SPLINT[-12:])],to='bead',pair=('A arm','terminal dT window'))
    sc.anneal('custom',[Segment('5prime binding arm',IGG[:11]),Segment('target extension',IGG[11:])],to='splint',pair=('5prime binding arm','primer arm'),mod5='p')
    sc.ligation_end('custom','5prime binding arm',kind='splinted',polarity='5-prime',owner='adapter')
    sc.ligation_end('bead','terminal dT window',kind='splinted',polarity='3-prime',owner='substrate')
    return sc

def primer_splint_scene():
    sc=Scene()
    sc.strand('custom',[Segment('5prime binding arm',IGG[:11]),Segment('target extension',IGG[11:])],mod5='p')
    sc.anneal('splint',[Segment('primer arm',SPLINT[:-12]),Segment('A arm',SPLINT[-12:])],to='custom',pair=('primer arm','5prime binding arm'))
    return sc

def sealed_window_scene():
    sc=Scene()
    sc.strand('joined',[Segment('terminal dT window','T'*12),Segment('custom5prime arm',IGG[:11]),Segment('target extension',IGG[11:])],label='Ligated terminal bead window; upstream bead architecture omitted')
    sc.anneal('splint',[Segment('primer arm',SPLINT[:-12]),Segment('A arm',SPLINT[-12:])],to='joined',pair=('A arm','terminal dT window'))
    sc.junction('joined','terminal dT window','custom5prime arm','sealed bead3′–primer5′ phosphodiester junction')
    sc.note('splint','Noncovalent splint remains in reaction until source bead washes; shown interface is not a complete bead oligo')
    return sc

def poly_a_cdna_reference():
    """Only the generic poly(A)-derived cDNA class in the human B-cell workflow."""
    return Construct([
        *source_bead().segments,
        role('human poly(A) RNA-derived cDNA and template-switch junction'),
        Segment('copied TSO DNA handle', revcomp(TSO_DNA), inferred=True),
    ], name='INFERRED human poly(A)-derived first-strand cDNA')



def nextera_n7_primer():
    return Construct([Segment('P7 tail', il.P7, 'p7', inferred=True),
                      Segment('i7 index', 'N' * 8, 'i7', placeholder=True, inferred=True),
                      Segment('Nextera i7-side entry', nx.S7, inferred=True)],
                     name='INFERRED — Nextera XT N7xx index primer')


I7_INDEX = feature('dart.capture.library_index', 'sample_index', 'unknown',
                   note='Nextera XT N7xx member for the study library unassigned')


def final_library():
    bead = source_bead().segments
    return Construct([
        Segment('Custom P5 hybrid', P5_HYBRID, 'p5', note='Source T*A*C; terminal phosphorothioates'),
        *bead[2:5],
        role('Human poly(A)-derived cDNA interval'),
        Segment('Nextera i7-side adaptor complement', revcomp(nx.ADAPTOR_S7), 'r2', inferred=True),
        Segment('i7 sample index', 'N' * 8, 'i7', placeholder=True, inferred=True, feature=I7_INDEX),
        Segment('P7 end', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — DART-seq poly(A)-derived library with Nextera XT i7 end')


def index_pcr(g, tagged):
    forward = g.input(
        'index_pcr_forward', 'Published custom P5-PCR hybrid', K.OLIGO,
        state=Construct([Segment('Source P5 hybrid', P5_HYBRID,
                                 note='T*A*C; two terminal phosphorothioate bonds')]))
    reverse = g.input('index_pcr_reverse', 'INFERRED — Nextera XT N7xx index primer; study member unassigned',
                      K.OLIGO, state=nextera_n7_primer(), inferred=True,
                      source='Illumina Nextera XT index primers (standard vendor chemistry, 2026-12-20 rule)')
    enzyme = g.input('index_pcr_enzyme', 'Source Nextera library PCR', K.CATALYST)
    nucleotides = g.input('index_pcr_nucleotides',
                          'Source library PCR nucleotide supply; formulation unassembled', K.MOLECULAR)
    bead = source_bead().segments
    template = Construct([*bead[1:5], role('Human poly(A)-derived cDNA interval'),
                          Segment('Nextera i7-side adaptor complement', revcomp(nx.ADAPTOR_S7), 'r2', inferred=True)],
                         name='INFERRED — gap-filled bead-end fragment')
    p5 = PCRPrimer('Custom P5 hybrid', P5_HYBRID, len(BEAD_HANDLE))
    n7 = PCRPrimer('Nextera XT N7xx index primer', il.P7 + 'N' * 8 + nx.S7, len(nx.S7), inferred=True)
    product = g.product('index_pcr_product', 'INFERRED — indexed DART-seq library copies', K.MOLECULAR,
                        state=final_library(), inferred=True)
    residual = g.product('index_pcr_residual', 'Other tagmented classes and original templates',
                         K.MOLECULAR, state=tagged.state)
    g.react('index_pcr', 'INFERRED — amplify bead-end fragments with the custom P5 hybrid and an N7 primer',
            S.PCR, ((tagged, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (enzyme, R.CATALYST), (nucleotides, R.NUCLEOTIDES)), (product, residual),
            geometry=PCRGeometry.exact(template, p5, n7, statement=(
                'INFERRED — the custom P5 hybrid anneals to the copied bead handle and the Nextera XT '
                'N7 primer to the transferred i7-side adaptor, so only fragments retaining the bead end '
                'and one Nextera end are amplified. The N7xx member is not reported.')),
            source='Published detailed protocol MOESM3, section 5b; Illumina Nextera XT index primers, '
                   'standard vendor chemistry')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Fragments without the bead end are not amplified; their recovery is unassigned.'))
    return product


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    bead=g.input('bead','Original Drop-seq oligo(dT) bead; terminal pairing window only represented',K.MOLECULAR,primary=True,state=source_bead(),chemical_state={'source_written':BEAD_WRITTEN,'attachment':'Bead linkage chemistry unassembled; source J12cellbarcode/N8UMI/T30 are exact declared classes'})
    bead_first=g.product('bead_first','Source12000beads for representative first ligation',K.MOLECULAR,state=bead.state)
    bead_others=g.product('bead_others','Actual remaining5–9 ligation-reaction bead contributions;12000perreaction; count within source6–10total range unassigned',K.MOLECULAR,state=bead.state)
    bead_rest=g.product('bead_rest','Unused initial bead stock, if any; amount/fate unassigned',K.MOLECULAR)
    g.react('bead_array_allocation','Allocate source6–10actualreaction contributions without choosing an invented exactcount',S.SPLIT,((bead,R.TEMPLATE),),(bead_first,bead_others,bead_rest));g.mark_terminal(Terminal(bead_rest.id,Disposition.UNRESOLVED,'Source unused stock outside selected6–10reactionarray unquantified.'))
    custom=g.input('custom','IgG_CustomPrimer /5Phos/'+IGG,K.OLIGO,state=Construct([Segment('IgG_CustomPrimer',IGG)]),chemical_state={'5prime':'source5Phos','source_ordering':'/5Phos/'+IGG})
    splint=g.input('splint','IgG_Splint',K.OLIGO,state=Construct([Segment('IgG_Splint',SPLINT)]))
    ligase=g.input('ligase','Source2µlT4DNA ligase per representative reaction;37C1h',K.CATALYST)
    ready=g.product('ready','IgG primer/splint duplex annealed95°C→14°C',K.MOLECULAR,state=primer_splint_scene())
    g.react('anneal','Anneal phosphorylated custom primer to splint',S.HYBRIDIZATION,
        ((custom,R.TEMPLATE),(splint,R.STRUCTURAL)),(ready,))
    others=g.input('other_toeholds','Other actual source annealed Bcell-panel toehold duplexes; whole pool assemblies not implemented',K.ADAPTER)
    pool=g.product('toehold_pool','Actual equimolar source toehold pool; selected IgG component base-resolved, other members unexpanded',K.MOLECULAR)
    g.react('toehold_pooling','Pool actual source annealed probe species; no synthetic IgG-only assay invented',S.POOL,((ready,R.TEMPLATE),(others,R.TEMPLATE)),(pool,))
    first_probe=g.product('first_probe','Source16µl pooled probe contribution for representative reaction',K.MOLECULAR)
    other_probe=g.product('other_probe','Source16µl per actual remaining5–9 reactions; cardinality unassigned',K.MOLECULAR)
    probe_rest=g.product('probe_rest','Untransferred prepared probe stock, if any; amount/fate unassigned',K.MOLECULAR)
    g.react('probe_array_allocation','Select actual per-reaction probe contributions',S.SPLIT,((pool,R.TEMPLATE),),(first_probe,other_probe,probe_rest));g.mark_terminal(Terminal(probe_rest.id,Disposition.UNRESOLVED,'Untransferred probe stock outside actual selected reactions.'))
    ligation_conditions=g.input('ligation_conditions','Source perreaction:16µlprobe+40µl50percentPEG4000+40µlT4buffer+72µlwater+2µlligase;12000beads',K.CONDITION)
    joined=g.product('joined','Ligated bead3prime IgG extension plus excess/noncovalent oligos',K.MOLECULAR,state=sealed_window_scene(),chemical_state={'selected_full_source_bead':source_bead(extended=True),'other_source_pool_members':'copresent, unimplemented'})
    g.react('ligation','Join bead3primeOH to custom primer5primephosphate',S.LIGATION,
        ((bead_first,R.TEMPLATE),(first_probe,R.STRUCTURAL),(ligase,R.CATALYST),(ligation_conditions,R.CONDITION)),(joined,),
        geometry=AdapterLigationGeometry.known('splinted',ligation_scene(),statement='Source IgG primer11-base interface and terminal12T pairing window only; no full bead-length or upstream architecture inference.'))
    heated=g.product('heated','Heat-treated ligation mixture, including free splint/oligos',K.MOLECULAR,state=joined.state, chemical_state=joined.chemical_state)
    heat=g.input('heat','65°C3min then ice',K.CONDITION)
    g.react('inactivate','Thermally inactivate ligase',S.THERMAL_TREATMENT,((joined,R.TEMPLATE),(heat,R.CONDITION)),(heated,))
    other_ligase=g.input('other_ligation_supplies','Actual repeated source2µlT4ligase per each remaining5–9reaction; stock counts/formulation unassigned',K.CATALYST)
    other_joined = g.product('other_joined', 'Parallel ligation mixtures in separate tubes',
                             K.MOLECULAR)
    g.react('other_ligations', 'Ligate the other bead and probe allocations in parallel', S.LIGATION,
            ((bead_others, R.TEMPLATE), (other_probe, R.STRUCTURAL),
             (other_ligase, R.CATALYST), (ligation_conditions, R.CONDITION)), (other_joined,),
            geometry=g.steps['ligation'].geometry)
    other_products = g.product('other_ligation_products',
                               'Parallel ligation mixtures after inactivation and cooling',
                               K.MOLECULAR)
    g.react('other_inactivate', 'Heat-inactivate and cool the other tubes before pooling',
            S.THERMAL_TREATMENT, ((other_joined, R.TEMPLATE), (heat, R.CONDITION)),
            (other_products,))
    pool_view = deepcopy(heated.state)
    pool_view.strand('other bead preparations', [role('Other cooled bead reactions and probe species')])
    pooled_beads=g.product('pooled_beads','Actual source6–10cooledligation preparations pooled',
                          K.MOLECULAR, state=pool_view, chemical_state=heated.chemical_state)
    g.react('bead_product_pool','Pool actual distinct representative and remaining reaction products',S.POOL,((heated,R.TEMPLATE),(other_products,R.TEMPLATE)),(pooled_beads,))
    washed=clean(g,'bead_washes',pooled_beads,'Washed DART-seq beads','TE-SDS once and TE-TW twice; remove wash supernatants')
    cells=g.input('cells','Human peripheral-blood B-cell transcripts in the source droplet workflow',K.BIOLOGICAL,primary=True)
    capture_cond=g.input('droplet_conditions','Source microfluidic cell/bead co-encapsulation/lysis and RNAhybridization; occupancy/yield unassigned',K.CONDITION)
    emulsion=g.product('captured_emulsion','Source droplet mixture with bead-captured RNA and other cellular material; not yet reverse-transcribed',
                       K.MOLECULAR, state=washed.state, chemical_state=washed.chemical_state)
    g.react('droplet_capture','Celllysis/RNAcapture on modified and unmodified bead oligos',S.BINDING,((cells,R.TEMPLATE),(washed,R.STRUCTURAL),(capture_cond,R.CONDITION)),(emulsion,))
    breaker=g.input('emulsion_break_conditions','Source SSC/perfluorooctanol emulsionbreak and physical bead recovery',K.CONDITION)
    recovered=g.product('recovered_bead_rna','Actual RNA-bearing recovered bead stock; background/cellmaterial carryover unassigned',K.MOLECULAR,state=emulsion.state, chemical_state=emulsion.chemical_state)
    oil=g.product('oil_reject','Source physically removed excess oil/phase fractions',K.WASTE)
    g.react('break_emulsion','Break emulsion and collect aqueous RNA-bearing beads BEFORE RT',S.EXTRACTION,((emulsion,R.TEMPLATE),(breaker,R.CONDITION)),(recovered,oil));g.discard(oil,'Source physically removed oil/phase fractions; not computational filtering.')
    recovered=clean(g,'pre_rt_washes',recovered,'Recovered source RNA-bearing beads ready for bulkRT','Source6xSSC and5xMaxima-buffer washes; no complete-purity inference')
    template=g.product('rt_template','Same-tube bead-associated capturedRNA template component; whole RNA unassembled',K.MOLECULAR)
    bead_primers=g.product('rt_bead_primers','Same recovered-bead-stock primer components, not fresh free oligos; selectedIgG fullbead component shown',K.OLIGO,state=recovered.chemical_state['selected_full_source_bead'])
    g.react('rt_bead_components', 'View RNA and bead-bound primers in the same recovered material; occupied RNA unresolved', S.GENERIC,
            ((recovered,R.TEMPLATE),), (template,bead_primers), changes_molecule=False)
    mix=g.input('rt_mix','Source fresh200µlpreparedRTmix perbeadaliquot:80water/40Maxima5xbuffer/40Ficoll/20dNTP/5RNaseinhibitor/10Maxima/5TSO',K.MOLECULAR)
    tso=g.product('tso','Copresent source5µl100µMTSO, template-switchacceptor; not a new RNApriming stock',K.OLIGO,state=Construct([Segment('TSO DNA prefix',TSO_DNA),Segment('terminal RNA guanosines','GGG',note='Source rGrGrG')]),chemical_state={'sugar':'DNA prefix plus source terminalrGrGrG'})
    rt=g.product('rt_enzyme','Copresent source10µlMaximaH-RT catalyst component',K.CATALYST)
    nt=g.product('rt_nucleotides','Copresent source20µl10mMdNTP component',K.MOLECULAR)
    rtbuf=g.product('rt_buffer','Copresent sourceMaxima/Ficoll/buffer conditions',K.CONDITION)
    g.react('rt_mix_components', 'View co-present components of the same prepared RT mix', S.GENERIC,
            ((mix,R.TEMPLATE),), (tso,rt,nt,rtbuf), changes_molecule=False)
    first_strand=poly_a_cdna_reference()
    first_strand_scene=Scene()
    first_strand_scene.strand('poly(A) cDNA',list(first_strand),label=first_strand.name)
    cdna=g.product('cdna','Human B-cell cDNA mixture with a representative poly(A)-derived strand',
                   K.MOLECULAR,state=first_strand_scene,chemical_state=first_strand)
    g.react('rt','Source bulkRT after emulsionbreak/washes:30minroomtemperature then45C2h',S.REVERSE_TRANSCRIPTION,((template,R.TEMPLATE),(bead_primers,R.STRUCTURAL),(tso,R.STRUCTURAL),(nt,R.STRUCTURAL),(rt,R.CATALYST),(rtbuf,R.CONDITION)),(cdna,))
    targeted_copy = Scene()
    targeted_copy.strand('IgG-primed bead strand', [
        *bead_primers.state,
        role('copied endogenous RNA; length and endpoint unassigned'),
    ], label='INFERRED — selected IgG-primed cDNA in the human B-cell comparison')
    targeted_copy.junction('IgG-primed bead strand', 'sourceT30', 'selected source IgGextension',
                           'Covalently attached bead primer')
    targeted_copy.junction('IgG-primed bead strand', 'selected source IgGextension',
                           'copied endogenous RNA; length and endpoint unassigned',
                           'Copy extends from the custom primer 3′ end')
    g.annotate(DetailView(cdna.id, 'INFERRED — endogenous IgG-targeted first-strand branch',
        'Figure 3a–b documents constant-region targeting and recovery of IgG cDNA in a human '
        'B-cell comparison. This selected strand retains the original bead barcode and UMI. '
        'The occupied RNA sequence, copied endpoint and subsequent template-switch state remain open.',
        state=targeted_copy))
    washed_cdna=clean(g,'post_rt_washes',cdna,'Washed cDNA-bearing beads','TE-SDS,twiceTE-TW,Tris washes')
    exo=g.input('exo','ExonucleaseI;37°C45min',K.CATALYST)
    digested=g.product('digested','Exonuclease-treated beads plus digestion products',K.MOLECULAR,
                       state=washed_cdna.state,chemical_state=washed_cdna.chemical_state)
    g.react('exonuclease','Digest unextended primers afterRT',S.DIGESTION,((washed_cdna,R.TEMPLATE),(exo,R.CATALYST)),(digested,))
    clean_cdna=clean(g,'post_exo_washes',digested,'Washed cDNA-bearing beads afterExoI','TE-SDS/TE-TW/water bead washes')
    clean_cdna=aliquot(g,'pcr_beads',clean_cdna,'Selected actual2000bead PCRcontribution; other sourcePCRtubes/stock unexpanded')
    smart=g.input('smart','One SMART PCR primer species',K.OLIGO,state=Construct([Segment('SMART PCR primer','AAGCAGTGGTATCAACGCAGAGT')]))
    pcr_mix=g.input('pcr_mix','Actual source25µl2xKAPAHiFiReadyMix for50µl/2000beadPCR; otherrecipe24.6µlwater+0.4µl100µMSMARTprimer',K.MOLECULAR)
    polymerase=g.product('polymerase','Copresent KAPAHiFi polymerase; source4cycles65C then11cycles67C',K.CATALYST)
    pcr_nt=g.product('pcr_nucleotides','Copresent sourceReadyMix nucleotide class; no separatefreshdose',K.MOLECULAR)
    pcr_buffer=g.product('pcr_buffer','Copresent sourceReadyMix buffer class',K.CONDITION)
    g.react('pcr_mix_components', 'View co-present components of the same ReadyMix addition', S.GENERIC,
            ((pcr_mix,R.TEMPLATE),), (polymerase,pcr_nt,pcr_buffer), changes_molecule=False)
    smart_primer=PCRPrimer('SMART PCR primer',smart.state.top(),len(smart.state))
    first_copy=PrimerExtension(first_strand,smart.state,len(smart.state),
        'INFERRED first copy of the human poly(A)-derived cDNA class in the same SMART PCR.')
    copied_reference=first_copy.product('INFERRED copied human poly(A)-derived duplex')
    copied=g.product('smart_first_copy','Mixture containing a representative human poly(A) copy',K.MOLECULAR,
                     state=copied_reference,chemical_state=copied_reference,inferred=True)
    g.react('copy_poly_a_cdna','INFERRED — make the first copy of the human poly(A) class',S.EXTENSION,
        ((clean_cdna,R.TEMPLATE),(smart,R.STRUCTURAL),(polymerase,R.CATALYST)),(copied,),geometry=first_copy)
    paired_parts = [
        replace(segment, top='X' * 24) if segment.is_role_token() else segment
        for segment in copied_reference
    ]
    amplicons = g.product('cdna_amplicons', 'Amplified human B-cell cDNA mixture',
                          K.MOLECULAR, inferred=True,
                          state=Scene.duplex(paired_parts,
                                             label='INFERRED — selected poly(A)-derived duplex'))
    g.react('cdna_pcr','Continue with one SMART primer species in the same PCR',S.PCR,
        ((copied,R.TEMPLATE),(smart,R.STRUCTURAL),(polymerase,R.CATALYST),(pcr_nt,R.STRUCTURAL),(pcr_buffer,R.CONDITION)),(amplicons,),
        geometry=PCRGeometry.symmetric(copied_reference,smart_primer,
            statement='The printed bead and template-switch handles support both sites on the inferred human poly(A)-derived copy. Other cDNA classes remain outside this reference.'))
    amplicons=clean(g,'cdna_cleanup',amplicons,'Purified amplified cDNA','0.6×SPRI AMPureXP')
    amplicons=qc(g,'cdna_qubit',amplicons,'SourceQubitDNAHS cDNA measurement; actualaliquot amount unassigned')
    amplicons=qc(g,'cdna_bioanalyzer',amplicons,'SourceBioAnalyzer cDNA QC; actualaliquot amount unassigned')
    amplicons=aliquot(g,'nextera_input',amplicons,'Actual source600pg cDNA forNexteraXT; transfer volume unassigned')
    tagstock=g.input('tagmentation_inventory','Aggregate actual sourceNexteraXTFC-131-1096 tagging reagent inventory; packaging/stockcounts unassigned',K.MOLECULAR)
    tn=g.product('transposase','Source tagmentation catalyst component; exact loadedcomplex/formulation unassembled',K.CATALYST)
    adapters=g.product('loaded_adapters','Same-source loaded adapter components; whole original ends unassembled, not freshly added free adapter stock',K.ADAPTER)
    g.react('tagmentation_components', 'View co-present tagging components of the same stock; formulation and loaded strands unresolved', S.GENERIC,
            ((tagstock,R.TEMPLATE),), (tn,adapters), changes_molecule=False)
    copied_bead_end = amplicons.state.strands['top'].segs
    tail_start = next(i for i, part in enumerate(copied_bead_end)
                      if part.name.endswith("sourceT30'"))
    tagged_view = Scene()
    tagged_view.strand(
        'retained bead-end strand',
        [Segment('Transferred Nextera i7-side adaptor', nx.ADAPTOR_S7, 'r2', inferred=True),
         role('Tagmented cDNA interval'),
         *[replace(part, inferred=True) for part in copied_bead_end[tail_start:]]],
        label='INFERRED — selected tagmented fragment retaining the bead-end contact',
    )
    tagged_view.strand('other fragments', [role('Other tagged and retained cDNA classes')])
    tagged = g.product('tagged', 'Tagmented amplified cDNA', K.MOLECULAR, state=tagged_view)
    g.react('tagment','Nextera cDNA tagmentation',S.TAGMENTATION,((amplicons,R.TEMPLATE),(tn,R.CATALYST),(adapters,R.STRUCTURAL)),(tagged,))
    indexed=index_pcr(g,tagged)
    lib=clean(g,'library_cleanup',indexed,'Targeted-capture DART-seq library','Source library purification',K.LIBRARY)
    lib=qc(g,'final_qubit',lib,'SourceQubitDNAHS final library measurement; aliquot unassigned')
    lib=qc(g,'final_bioanalyzer',lib,'SourceBioAnalyzer final library QC; aliquot unassigned')
    lib=aliquot(g,'loading',lib,'Selected actualNextSeq500 library contribution; loading/pooling amounts unassigned')
    p5_arm, barcode, umi = list(lib.state)[:3]
    if (p5_arm.top != P5_HYBRID or barcode.feature.role != 'cell_barcode'
            or umi.feature.role != 'umi'):
        raise ValueError('The retained P5 copy must carry the barcode and UMI next to its custom arm')
    read1_site = Segment('Copied custom Read 1 footprint',
                         p5_arm.top[-len(CUSTOM_READ1):], inferred=True)
    reference = Scene.duplex((read1_site, barcode, umi),
                             label='INFERRED — human poly(A) library barcode-end duplex')
    read1_oligo = Segment('Source custom Read 1 primer', CUSTOM_READ1)
    reference.anneal('read1', [read1_oligo], to='bottom',
                     pair=(read1_oligo.name, read1_site.name + "'"))
    g.annotate(DetailView(lib.id, 'INFERRED — custom Read 1 contact at the human barcode end',
        'The source custom Read 1 order matches the suffix written by the custom P5 hybrid. '
        'On the represented P5-bearing copy carried through cleanup, the next 20 bases are '
        'the 12-base cell barcode and 8-base UMI. The distal Nextera end stays unresolved.',
        state=reference))
    run_source = 'Published DART-seq Detailed Protocol, Nextera library prep and sequencing, step 5d'
    read1_stock = g.input('custom_read1_stock', 'Source custom Read 1 primer for the human cDNA library',
                          K.OLIGO, state=Construct([read1_oligo]), source=run_source)
    submitted = g.product('submitted_library', 'Retained human cDNA library for paired-end acquisition',
                          K.LIBRARY, state=lib.state, inferred=lib.inferred)
    g.react('submit_library', 'Submit the prepared human cDNA library with its custom Read 1 primer',
            S.GENERIC, ((lib, R.TEMPLATE), (read1_stock, R.STRUCTURAL)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((read1_stock.id, 'submit_library', submitted.id), run_source)
    read1 = sp.custom('Read 1', 'DART-seq custom Read 1', CUSTOM_READ1, run_source)
    g.sequence(submitted, SequencingPlan(
        submitted.state, (read1, sp.NEXTERA['I1'], sp.NEXTERA['R2']),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 20, 'Read 2': 130},
        deposited_reads=(ARCHIVE,),
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        limitation='Main Methods and published detailed protocol specify NextSeq 500, '
                   'Read 1 of 20 bases and Read 2 of 130 bases. The detailed protocol names '
                   'the custom Read 1 primer. The Nextera XT i7 end is standard vendor chemistry '
                   'drawn as inferred; the N7xx member and index-read cycles are not reported.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.declare_reviewed_scope(ADDITIONAL_REVIEWED,SOURCE)
    g.add_source_item(SourceItem(
        'native_capture_and_library_assembly', 'Native occupied capture and amplified library ends',
        'The detailed protocol and oligo table establish the selected library operations. '
        'Local contact models do not establish complete capture pool occupancy, '
        'all retained molecular populations or the distal Nextera arm.'))
    g.add_source_item(SourceItem(
        'native_paired_primer_assignment', 'Native paired sequencing and sample index contacts',
        'The Methods give NextSeq 500, 20/130-base mate cycles and a custom Read 1 '
        'oligo. The local Read 1 result is conditional. The actual distal primer and '
        'sample-index acquisitions for the selected library are unassigned.'))
    g.cover_source_item(SourceCoverage(
        'native_capture_and_library_assembly', 'modelled', 'index_pcr',
        'Reviewed 2026-12-20 against the published detailed protocol MOESM3 (bead classes, TSO, SMART PCR, '
        'section 5 Nextera XT FC-131-1096 with the custom P5 hybrid) and Supplementary Table 1. The '
        'representative human poly(A)-derived class is carried from bead capture to the indexed library; '
        'the IgG component is shown as the base-resolved targeted member and other panel members share '
        'its route. The distal Nextera XT i7 end is standard vendor chemistry drawn as inferred '
        '(user rule 2026-12-20).'))
    g.cover_source_item(SourceCoverage(
        'native_paired_primer_assignment', 'modelled', 'submitted_library',
        'Reviewed 2026-12-20: custom Read 1 primer from MOESM3 step 5d lands beside the 12-base barcode '
        'and 8-base UMI; Read 2 uses the standard Nextera Read 2 site of the i7-side adaptor; the N7xx '
        'member and index-read cycles are declared unassigned. NextSeq 500 20/130 from the Methods; '
        'SRR7064036 stores 20/131.'))
    return g

def detail():
    sc=Scene();sc.strand('source_bead',list(source_bead()),label='PublishedMOESM3 bead classes; sourceJ12/N8 actual members unassigned')
    return panel(sc.rows(),caption='Full source-provided bead baseclasses; T7,handle,J12cellbarcode,N8UMI,T30. Exact beadcoupling chemistry not assigned.')+panel(ligation_scene().rows(),caption='Source IgG splinted-ligation interface (partial terminal window)')+panel(sealed_window_scene().rows(),caption='Selected sealed IgG component; other actual pool members not yet assembled')+info('Source customRead1: '+CUSTOM_READ1+'; source P5hybrid: '+P5_HYBRID[:-2]+'*A*C. TSO DNAprefix '+TSO_DNA+' followed by rGrGrG. The human barcode-end view checks one conditional Read 1 footprint. Native occupancy and the distal Nextera end remain unassigned.')

REVIEWED=('bead', 'custom', 'splint', 'ligase', 'ready', 'joined', 'heat', 'heated', 'bead_washes_selection', 'bead_washes_kept', 'bead_washes_waste', 'cells', 'tso', 'rt_enzyme', 'cdna', 'post_rt_washes_selection', 'post_rt_washes_kept', 'post_rt_washes_waste', 'exo', 'digested', 'post_exo_washes_selection', 'post_exo_washes_kept', 'post_exo_washes_waste', 'smart', 'polymerase', 'cdna_amplicons', 'cdna_cleanup_selection', 'cdna_cleanup_kept', 'cdna_cleanup_waste', 'transposase', 'loaded_adapters', 'tagged', 'index_pcr_forward', 'index_pcr_reverse', 'index_pcr_enzyme', 'index_pcr_product', 'library_cleanup_selection', 'library_cleanup_kept', 'library_cleanup_waste', 'anneal', 'ligation', 'inactivate', 'bead_washes', 'rt', 'post_rt_washes', 'exonuclease', 'post_exo_washes', 'cdna_pcr', 'cdna_cleanup', 'tagment', 'index_pcr', 'library_cleanup')
def extra_checks(c,g):
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name
    original=source/SOURCE_FILE
    if original.exists():
        text=''.join(original.read_text().split())
        for oligo in TRANSCRIBED:
            c('Verified original transcription '+oligo,oligo in text)
    else:c.skip('Original transcription checks','External original unavailable')
    source_checks(c,g)


SOURCE_FILE='s41592-018-0259-9_supp_NIHMS1512056-supplement-Sup_Table_1.xlsx.txt'
TRANSCRIBED=('/5Phos/'+IGG,SPLINT)
def source_checks(c,g):
    from chemdraw import revcomp
    c('IgG splint arm is reverse complement of primer5prime arm',revcomp(IGG[:11]),SPLINT[:-12])
    c('Sealed strand appends custom primer once', ''.join(x.top for x in sealed_window_scene().strands['joined'].segs),'T'*12+IGG)
    c('Geometry is a source-known partial splinted interface',g.steps['ligation'].geometry.kind,'splinted')
    sc=ligation_scene()
    c('Ligation termini are adjacent in computed scene',sc.strands['bead'].span('terminal dT window')[1],sc.strands['custom'].span('5prime binding arm')[0])

def render_page():
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    retained = Workflow(MolecularState(
        'Barcode-bearing first-strand cDNA from a human poly(A) transcript',
        tuple(graph.materials['cdna'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('cdna_amplicons', 'Copy the bead-derived first strand into an amplified duplex',
         'The SMART primer copies both ends; the copy carries the cell barcode and UMI next to the bead handle.'),
        ('tagged', 'INFERRED — tagment the amplified cDNA; follow a bead-end fragment',
         'Tn5 joins a Nextera i7-side adaptor inside the cDNA. The fragment keeps the bead end.'),
        ('submitted_library', 'INFERRED — add P5 and P7 with the custom P5 hybrid and an N7 primer',
         'The custom P5 hybrid writes the custom Read 1 site beside the cell barcode and UMI.'),
    ):
        state = graph.materials[key].state
        if isinstance(state, Construct):
            state = Scene.duplex(list(state), label=state.name,
                                 unpaired=tuple(x.name + "'" for x in state if x.is_role_token()))
        retained.react(action, state.rows(), name=action, note=caption)
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return '\n'.join([head(TITLE),f'<div class="wrap"{complete}><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="01_dart_targeted.html">Research notes</a> · '
        '<a href="https://doi.org/10.1038/s41592-018-0259-9">Saikia et al., Nature Methods 2019</a></p>',
        '<p>Drop-seq beads are extended with targeted primers so that each bead captures both '
        'poly(A) RNA and chosen transcripts such as immunoglobulin constant regions. The open route '
        'follows the poly(A)-derived library class; the IgG-targeted components are shown below. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        info('INFERRED: the paper names the Nextera XT kit but not its index primer. The Nextera i7-side '
             'adaptor and N7xx primer are drawn as standard vendor chemistry; the study index member is '
             'not reported.'),
        '<h2>Library preparation from the retained cDNA</h2>',
        workflow_panel(retained),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '<details><summary>Full human library route</summary>',
        workflow_panel(workflow_from_protocol_graph(graph,'submitted_library')),
        '</details>',
        '<details><summary>IgG-targeted bead components</summary>', detail(),
        '</details>',
        SequencingReadout(
            'submitted_library',
            caption='INFERRED — poly(A)-derived DART-seq library with a Nextera XT i7 end',
            note='Read 1 (20 bases, custom primer) reads the 12-base cell barcode and 8-base UMI. '
                 'Read 2 (130 bases) reads the cDNA from the Nextera end. The matched archive stores '
                 '20 and 131 bases.').render(graph),
        '</div>'])


def selftest():
    from checks import Check
    c=Check(); g=protocol_graph()
    issues=g.publication_problems()
    c('Graph passes publication after the 2026-12-20 review',issues,[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    extra_checks(c,g)
    ports=lambda key:tuple(p.material for p in g.steps[key].inputs)
    c('actual arraypool combines distinct source reactions',ports('bead_product_pool'),('heated','other_ligation_products'))
    c('other reactions use allocated other bead contribution','bead_others' in ports('other_ligations'),True)
    c('other reactions use allocated probe contribution','other_probe' in ports('other_ligations'),True)
    c('no RTcatalyst in droplet capture',any(p.role is R.CATALYST for p in g.steps['droplet_capture'].inputs),False)
    c('RT uses inventory from actual postbreak wash',ports('rt_bead_components'),('pre_rt_washes_kept',))
    c('TSO and enzyme derive from one actual200ulmix',ports('rt_mix_components'),('rt_mix',))
    c('no fresh loaded adapter supplied as independent dose',ports('tagmentation_components'),('tagmentation_inventory',))
    c('Single SMART primer species supplies both inward sites on the human poly(A) copy',
      g.steps['cdna_pcr'].geometry.symmetric_species,True)
    c('Continued SMART amplification uses the copied cDNA reference',
      g.steps['cdna_pcr'].inputs[0].material,'smart_first_copy')
    c('known custom P5 hybrid actually used',g.materials['index_pcr_forward'].state.top(),P5_HYBRID)
    c('known RTprimers preserve cell identity',source_bead().get('sourceJ12 cellbarcode').feature.role,'cell_barcode')
    c('full source cell feature survives bead ligation',g.materials['joined'].chemical_state['selected_full_source_bead'].get('sourceJ12 cellbarcode').feature,source_bead().get('sourceJ12 cellbarcode').feature)
    c('known N8 source semanticUMI',source_bead().get('sourceN8 UMI').feature.role,'umi')
    c('source selected600pg remainder retained',g.terminals['nextera_input_remainder'].disposition,Disposition.UNRESOLVED)
    c('source actual finalQC typed',g.materials['final_bioanalyzer_qc'].kind,K.QC)
    c('full assembly is covered as modelled, not excluded',g.source_coverage['native_capture_and_library_assembly'].disposition,'modelled')
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/'s41592-018-0259-9_supp_NIHMS1512056-supplement-2.pdf.txt','ExactpublishedMOESM3protocolp3')
    if have(c,source,label='DART exactpublished protocol orderings'):
        text=''.join(source.path.read_text().split())
        for name,body in [('bead',BEAD_WRITTEN),('TSO',TSO_DNA+'rGrGrG'),('customP5PS',P5_HYBRID[:-2]+'*A*C'),('customRead1',CUSTOM_READ1)]:
            c('whole original protocol '+name,body in text,True)
    c.report(exit_on_fail=True)

BEAD_HANDLE='AAGCAGTGGTATCAACGCAGAGTAC'
BEAD_WRITTEN='TTTTTTT'+BEAD_HANDLE+'J'*12+'N'*8+'T(30)'
TSO_DNA='AAGCAGTGGTATCAACGCAGAGTGAAT'
CUSTOM_READ1='GCCTGTCCGCGG'+BEAD_HANDLE
P5_HYBRID=il.P5+CUSTOM_READ1
def source_bead(*,extended=False):
    parts=[Segment('sourceT7','T'*7),Segment('source PCRhandle',BEAD_HANDLE),Segment('sourceJ12 cellbarcode','N'*12,placeholder=True,feature=feature('dart.cell','cell_barcode','unknown',note='Source J12split-pool class; actual member unassigned')),Segment('sourceN8 UMI','N'*8,placeholder=True,feature=feature('dart.umi','umi','random')),Segment('sourceT30','T'*30)]
    if extended:parts.append(Segment('selected source IgGextension',IGG))
    return Construct(parts,name='Publishedprotocol sourcebead class'+(' withselectedIgGcomponent' if extended else ''))
def qc(g,key,stock,label):
    measured = g.product(key + '_qc', label, K.QC, state=stock.state)
    remaining = g.product(key + '_remaining', 'Remaining stock after analytical allocation',
                          stock.kind, state=stock.state, chemical_state=stock.chemical_state)
    g.react(key,label,S.SPLIT,((stock,R.TEMPLATE),),(measured,remaining))
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Actualsource QC contribution, not sequencing material.'))
    return remaining
ADDITIONAL_REVIEWED=('bead_array_allocation','other_toeholds','toehold_pooling','probe_array_allocation','ligation_conditions','other_ligation_supplies','other_ligations','other_inactivate','bead_product_pool','droplet_conditions','droplet_capture','emulsion_break_conditions','break_emulsion','pre_rt_washes_selection','pre_rt_washes','rt_bead_components','rt_mix','rt_mix_components','pcr_beads','copy_poly_a_cdna','pcr_nucleotides','pcr_mix','pcr_mix_components','cdna_qubit','cdna_bioanalyzer','nextera_input','tagmentation_inventory','tagmentation_components','index_pcr_nucleotides','final_qubit','final_bioanalyzer','loading','loading_selected')
