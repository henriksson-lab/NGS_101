"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_model import role
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def capture_rna_contact():
    """Representative RNA contact. The genomic DNA has its own material role."""
    sc = Scene()
    region = Segment('Xist RNA target region', 'X' * 24, placeholder=True, inferred=True)
    complement = Segment('antisense RNA probe region', 'x' * 24, placeholder=True, inferred=True)
    sc.strand('target RNA', [region], label='INFERRED — endogenous Xist RNA region')
    sc.anneal('capture probe', [complement], to='target RNA',
              pair=(complement.name, region.name), label='INFERRED — biotinylated antisense RNA')
    sc.note('capture probe', 'One intended 120-nt complementary region, drawn schematically. '
                            'Probe ends and the distribution of biotinylated U residues are open.')
    sc.strand('associated DNA',
              [Segment('associated chromatin DNA', '[associated chromatin DNA]', placeholder=True)],
              label='Separate DNA population carried with the captured RNA complex')
    return sc

def released_library_input():
    sc=Scene()
    sc.strand('genomic fragment', [
        Segment('captured genomic DNA', '[released genomic DNA]', placeholder=True)
    ], label='Selected DNA fragment class for library preparation')
    sc.strand('companion material', [
        Segment('release companions', '[RNA, probe and other release companions]', placeholder=True)
    ], label='Separate material with unresolved recovery')
    return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    supplies=g.input(key+'_reagent','Actualsource supplies: '+reagent+'; exactcomposition/stockpackagingunassembled',K.MOLECULAR)
    inputs=[(x,R.TEMPLATE)];kwargs={}
    if kind==S.PCR:
        enzyme=g.product(key+'_enzyme','ActualsourcePCRpolymerasefunction, identityunreviewed',K.CATALYST);nt=g.product(key+'_nt','ActualsourceDNA-PCRnucleotidefunction, amounts/formulationunreviewed',K.MOLECULAR);f=g.product(key+'_primer_f','ActualsourcePCRforwardprimerclass, fullbody/promoterdirectionunreviewed',K.OLIGO);r=g.product(key+'_primer_r','ActualsourcePCRreverseprimerclass, fullbody/promoterdirectionunreviewed',K.OLIGO);buf=g.product(key+'_conditions','ActualsourcePCRconditions, detailedSIunreviewed',K.CONDITION)
        g.react(key+'_parts','ActualPCRsupplyfunctions, no namedpremixorindividualfreshdoseclaim',S.GENERIC,((supplies,R.TEMPLATE),),(enzyme,nt,f,r,buf),changes_molecule=False)
        inputs.extend(((enzyme,R.CATALYST),(nt,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(buf,R.CONDITION)))
        kwargs['geometry'] = PCRGeometry.unavailable(
            x.state,
            reason="The input is the microarray-synthesized Xist oligo pool. "
                   "The published Methods establish the tiled target regions and PCR "
                   "addition of a T7 promoter. Complete input ends and primer contacts remain unresolved.")
    elif key in {'sonicate','proteinase_release'} or catalyst:
        enzyme=g.product(key+'_enzyme','ActualsourceTURBODNase catalyst' if key=='sonicate' else 'ActualsourceProteinaseK catalyst' if key=='proteinase_release' else 'Actualsourcecatalyticfunction',K.CATALYST)
        other=g.product(key+'_other','Otheractualsourceaddedmolecularsupplies, dosesunassembled',K.MOLECULAR);conditions=g.product(key+'_conditions',label+'; actualsourceconditions',K.CONDITION)
        g.react(key+'_parts','Actualadditiongroupcomponents, notextrafreshenzyme/reagentdoses',S.GENERIC,((supplies,R.TEMPLATE),),(enzyme,other,conditions),changes_molecule=False)
        inputs.extend(((enzyme,R.CATALYST),(other,R.STRUCTURAL),(conditions,R.CONDITION)))
    else:
        inputs.append((supplies,R.STRUCTURAL))
        if kind in {S.CROSS_LINKING,S.EXTRACTION}:
            conditions=g.input(key+'_conditions',label+'; actualsourceconcentration/time',K.CONDITION);inputs.append((conditions,R.CONDITION))
    if kind==S.GENERIC:kwargs['changes_molecule']=False
    y=g.product(key+'_product',product or label+'; sourcecompanions retaineduntilactualworkup',K.MOLECULAR,state=state,chemical_state=chemical_state)
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='PublishedScience3411237973 first-partyCaltechPDF source_pdf_61caebc669c26ad8bbc5.pdf printedtitle/DOI/date verified, Methods655–699 (pp5–6)/Fig1. AssociatedAMPMC3778663 Methods138 comparedonlyselectedscope. Deposited Science Supporting Materials pp. 6–7 reviewed for capture/recovery and sequencing.'
RAP_DNA_DEPOSIT = 'https://www.ncbi.nlm.nih.gov/sra/SRR850654'
@dataclass(frozen=True)
class AntisenseRNAProbe:
    region:str
    biotin_u_positions:tuple
    def __post_init__(self):
        if not self.region or set(self.region)-set('ACGU'):raise ValueError('ExplicitRNAcapture-region,notDNAprobe required')
        if len(set(self.biotin_u_positions))!=len(self.biotin_u_positions) or any(type(i)!=int or not 0<=i<len(self.region) or self.region[i]!='U' for i in self.biotin_u_positions):raise ValueError('SelectedbiotinUTPpositions mustidentifyRNAU; incorporationfractionunpredicted')
    def target_reference(self):return revcomp(self.region.replace('U','T')).replace('T','U')
    def capture_association(self,dna_id,rna_id):
        if not dna_id or not rna_id:raise ValueError('IndependentcapturedDNAandendogenousRNAidentitiesrequired')
        return {'probe_region':self.region,'probe_biotin_u':self.biotin_u_positions,'captured_dna':dna_id,'endogenous_rna':rna_id,'dna_direct_biotin':()}

def protocol_graph():
    g=ProtocolGraph('RAP-DNA — published2013RNA-probe capture',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Wild-type female mouse F1 2-1 ES cells with endogenous Xist, before crosslinking',K.BIOLOGICAL,primary=True,
                  source='Engreitz et al. Supporting Materials, ES cell lines and Female ES cell differentiation time course')
    template = scene("microarray oligo", "[representative 120-nt Xist target region]")
    template.note("microarray oligo", "One member of the tiled DNA pool. The view covers its "
                  "target region and leaves synthesis handles and complete ends unresolved.")
    templates = g.input("probe_dna_templates", "Microarray-synthesized Xist DNA oligo pool",
                        K.OLIGO, state=template)
    probe_source = 'Engreitz et al. deposited Science Supporting Materials p. 5, Probe generation'
    enriched = op(g, 'probe_enrichment_pcr', templates,
                  'Amplify the selected tiled Xist probe pool',
                  S.PCR, reagent='Phusion High-Fidelity PCR Master Mix and source probe-set primers',
                  state=templates.state)
    promoter = Segment('Source T7 promoter region', 'GGATTCTAATACGACTCACTATAGGG')
    transcribed_region = Segment('Xist probe template interval', 'X' * 24, placeholder=True,
                                 note='Schematic span. Table S4/S5 are separate source files.')
    promoter_view = Scene.duplex((promoter, transcribed_region),
                                 label='T7 promoter-bearing probe template duplex')
    promoter_view.note('top', 'The deposited supplement gives the promoter order. Other oligo '
                              'domains and exact primer landing sites remain open.')
    p = op(g, 'probe_pcr', enriched, 'Add the printed T7 promoter in the second PCR',
           S.PCR, reagent='Source promoter-addition primers with full orders open',
           state=promoter_view)
    ivt=g.input('ivt_supplies','Source RNA transcription supplies for the selected probe pool',
                K.MOLECULAR, source=probe_source)
    utp=g.product('biotin_utp','Source 16-biotin-UTP RNA substrate',K.MOLECULAR)
    othernt=g.product('other_ivt_nt','Co-present transcription nucleotide substrates',K.MOLECULAR)
    t7=g.product('t7','T7 RNA polymerase',K.CATALYST)
    cond=g.product('ivt_conditions','Physical transcription conditions',K.CONDITION)
    g.react('ivt_parts','Identify contributions to the probe transcription reaction',
            S.GENERIC,((ivt,R.TEMPLATE),),(utp,othernt,t7,cond),changes_molecule=False,
            source=probe_source)
    ivt_view = deepcopy(p.state)
    ivt_view.strand('antisense RNA', (Segment('Xist probe RNA body', '[antisense capture region]',
                                             placeholder=True),))
    probe=g.product('rna_probe_mix','Biotinylated antisense RNA and carried DNA templates',
                    K.MOLECULAR,state=ivt_view)
    g.react('probe_ivt','Transcribe the promoter-bearing Xist probe templates',
            S.TRANSCRIPTION,((p,R.TEMPLATE),(utp,R.STRUCTURAL),(othernt,R.STRUCTURAL),
                             (t7,R.CATALYST),(cond,R.CONDITION)),(probe,),source=probe_source)
    dnase = g.input('probe_dnase', 'Source TURBO DNase for template removal', K.CATALYST,
                    source=probe_source)
    retained_rna = ivt_view.strands['antisense RNA'].segs
    rna_view = Scene()
    rna_view.strand('antisense RNA', retained_rna,
                    label='Xist probe; positions of biotinylated U unassigned')
    digested_view = deepcopy(rna_view)
    digested_view.strand('DNA fragments', (
        Segment('Digested template population', '[DNA fragments; endpoints unassigned]',
                placeholder=True),
    ))
    digested = g.product('probe_after_dnase', 'Probe RNA and DNA digestion products',
                         K.MOLECULAR,state=digested_view)
    g.react('probe_template_digest','Digest the original probe-template DNA',
            S.DIGESTION,((probe,R.TEMPLATE),(dnase,R.CATALYST)),(digested,),source=probe_source)
    probe=clean(g,'probe_preparation',digested,'Recover the RNA probes on an RNeasy column',
                state=rna_view)
    g.declare_reviewed_scope((
        templates.id, 'probe_enrichment_pcr_reagent', 'probe_enrichment_pcr_parts',
        'probe_enrichment_pcr', 'probe_pcr_reagent', 'probe_pcr_parts', 'probe_pcr',
        ivt.id, 'ivt_parts', 'probe_ivt', dnase.id, 'probe_template_digest',
        'probe_preparation_condition', 'probe_preparation',
    ), probe_source)
    x=op(g,'dsg',cells,'Source2mMDSG45min',S.CROSS_LINKING,reagent='SourceDSG')
    x=op(g,'fa',x,'Source3%formaldehyde10min',S.CROSS_LINKING,reagent='Sourceformaldehyde')
    g.declare_reviewed_scope(('dsg', 'dsg_conditions', 'dsg_reagent',
                              'fa', 'fa_conditions', 'fa_reagent'),
                             'Deposited Science Supporting Materials p. 5, Crosslinking')
    x=op(g,'lyse',x,'Sourcecelllysis/chromatinfragmentationpreparation',S.EXTRACTION,reagent='Sourcebufferdetails inactualSIunreviewed')
    chromatin = Scene()
    chromatin.strand('crosslinked chromatin DNA',
                     [Segment('Fragmented chromatin DNA', '[genomic DNA core]', placeholder=True)])
    chromatin.strand('endogenous RNA',
                     [Segment('Xist-containing cellular RNA', '[Xist and other RNA]', placeholder=True)])
    chromatin.note('crosslinked chromatin DNA',
                   'DNA and RNA are separate strands in a heterogeneous crosslinked lysate.')
    x=op(g,'sonicate',x,'SourcesonicationplusTURBODNase100–300bpchromatinfragments',S.FRAGMENTATION,reagent='Sourcesonication/TURBODNase',product='FragmentedcrosslinkedDNA/RNA/protein withDNAcleavageproducts andothercompanions; no exactcut/enddistributionasserted',state=chromatin)
    preparation_source = 'Engreitz et al. Supporting Materials pp. 5–6, Lysate Preparation and Purification'
    stop = g.input('dnase_stop_chelator', 'EDTA and EGTA added on ice to stop DNase',
                   K.CONDITION, source=preparation_source)
    stopped = g.product('stopped_chromatin_lysate', 'Crosslinked chromatin lysate after stopping DNase',
                        K.MOLECULAR, state=x.state)
    g.react('stop_fragmentation', 'Stop DNase digestion before hybridization buffer adjustment',
            S.QUENCHING, ((x,R.TEMPLATE),(stop,R.CONDITION)), (stopped,), source=preparation_source)
    x=op(g,'denaturing_conditions',stopped,'Adjust the lysate to RAP hybridization buffer',
         S.GENERIC,reagent='RAP buffer containing 3 M guanidine thiocyanate',state=stopped.state)
    spin = g.input('clarifying_spin', '16,000 × g clearing spin', K.CONDITION,
                   source=preparation_source)
    clarified = g.product('clarified_lysate', 'Cleared lysate in hybridization buffer',
                          K.MOLECULAR, state=x.state)
    debris = g.product('clarification_debris', 'Separated pellet from the clearing spin', K.WASTE)
    g.react('clarify_rap_lysate', 'Recover the cleared RAP lysate before preclear',
            S.CLEANUP, ((x,R.TEMPLATE),(spin,R.CONDITION)), (clarified,debris),
            source=preparation_source)
    g.discard(debris, 'The insoluble fraction leaves with the clearing spin.')
    beads = g.input('preclear_beads', 'Streptavidin magnetic beads for preclear', K.SELECTION,
                    source=preparation_source)
    kept = g.product('precleared', 'Precleared lysate for Xist hybridization', K.MOLECULAR,
                     state=clarified.state)
    bound = g.product('preclear_bound', 'Removed bead-associated preclear fraction', K.MOLECULAR)
    g.react('preclear', 'Preclear the heated lysate with streptavidin beads',
            S.AFFINITY_CAPTURE, ((clarified,R.TEMPLATE),(beads,R.SELECTION)), (kept,bound),
            source=preparation_source)
    g.mark_terminal(Terminal(bound.id,Disposition.UNRESOLVED,
                             'The composition and later fate of the removed fraction remain open.'))
    g.declare_reviewed_scope((
        'lyse_reagent', 'lyse_conditions', 'lyse', 'sonicate_reagent', 'sonicate_parts',
        'sonicate', stop.id, 'stop_fragmentation', 'denaturing_conditions_reagent',
        'denaturing_conditions', spin.id, 'clarify_rap_lysate', beads.id, 'preclear',
    ), preparation_source)
    condition=g.input('hyb_conditions','Sourceheatedlysate/RNAprobes45C2h',K.CONDITION);y = g.product('hybridized', 'RNA probe and chromatin complex mixture with free probes',
                  K.MOLECULAR, state=capture_rna_contact(), inferred=True)
    g.react('hybridize','INFERRED RNA contact — hybridize the antisense probes to Xist',S.HYBRIDIZATION,((kept,R.TEMPLATE),(probe,R.STRUCTURAL),(condition,R.CONDITION)),(y,))
    g.declare_reviewed_scope(('hyb_conditions', 'hybridize'),
                             'Deposited Science Supporting Materials pp. 5–6, RAP and figure 1A')
    beads=g.input('capture_beads','SourcestreptavidincoatedbeadsforbiotinRNAprobecomplexes',K.SELECTION);yes=g.product('bound','Sourceprobe-boundRNA/chromatinDNA/proteinbeadpreparation',K.MOLECULAR,state=y.state);no=g.product('capture_unbound','Physicallyseparatedunboundcapturecompanion, sourceexactfateunassigned',K.MOLECULAR)
    g.react('capture','Sourceprobecomplexstreptavidincapture',S.AFFINITY_CAPTURE,((y,R.TEMPLATE),(beads,R.SELECTION)),(yes,no));g.mark_terminal(Terminal(no.id,Disposition.UNRESOLVED,'Noidealpurity orsourceunstateddownstreamfate.'))
    x=clean(g,'wash',yes,'Sourcesix45Cwashes retainingbeadprobe/chromatinpreparation',state=yes.state)
    g.declare_reviewed_scope(('capture_beads','capture','wash_condition','wash'),
                             'Deposited RAP Supporting Materials p. 6, capture and wash')
    x=op(g,'proteinase_release',x,'Release DNA and reverse crosslinks in the DNA elution branch',
         S.DEPROTEINIZATION,reagent='Proteinase K, NaCl and RAP Elution Buffer',
         product='Released genomic DNA and co-present RNA, probes, peptides and beads before workup',
         state=released_library_input())
    g.declare_reviewed_scope(('proteinase_release_reagent', 'proteinase_release_parts',
                              'proteinase_release'),
                             'Deposited Science Supporting Materials p. 6, Eluting for DNA sequencing')
    recovery_source = 'Engreitz et al. Science 2013, published PDF pp. 1–2 and 7, RAP recovery and library preparation'
    recovery = g.input('released_dna_recovery_condition', 'Source DNA isolation workup after release; exact procedure open',
                       K.SELECTION, source=recovery_source)
    fragment = Segment('Recovered genomic insert', 'X' * 24, placeholder=True)
    genomic_interior = Scene.duplex([fragment], label='Selected genomic DNA duplex interior')
    genomic_interior.note('top', 'Native termini and the sequence of the genomic insert remain open.')
    purified = g.product('isolated_dna_library_input', 'Recovered co-purified genomic DNA for library preparation',
                         K.MOLECULAR, state=genomic_interior)
    remainder = g.product('released_dna_recovery_remainder',
                          'Source material outside the recovered DNA preparation; exact composition open',
                          K.MOLECULAR)
    g.react('recover_released_dna', 'Recover the co-purified genomic DNA after proteinase release',
            S.EXTRACTION, ((x, R.TEMPLATE), (recovery, R.SELECTION)), (purified, remainder),
            source=recovery_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'The detailed isolation procedure and residual material fate remain open.'))
    g.declare_reviewed_scope(('released_dna_recovery_condition','recover_released_dna'),
                             recovery_source)
    library_source = 'Engreitz et al. 2013, deposited Science Supporting Materials p. 7, RAP DNA sequencing'
    kit_source = ('NEB E6240, Protocol for Use with End User Supplied Primers and Adaptors, '
                  'End Repair through post-ligation Clean Up; study revision open')
    repaired = g.product('rap_library_repaired','Reference blunt DNA for library preparation',
                         K.MOLECULAR,state=Scene.duplex([fragment]),inferred=True)
    repair = g.input('rap_library_repair_mix','Reference NEB end-repair enzyme mix',K.CATALYST,source=kit_source)
    g.react('repair_library_ends','INFERRED — end-repair the purified genomic DNA',S.END_REPAIR,
            ((purified,R.TEMPLATE),(repair,R.CATALYST)),(repaired,),source=kit_source)
    repaired = clean(g,'rap_repaired_cleanup',repaired,'INFERRED — recover the repaired DNA before dA tailing',state=repaired.state)
    tail = g.input('rap_tail_enzyme','Reference Klenow fragment (3′→5′ exo−) tailing enzyme',
                   K.CATALYST,source=kit_source)
    tail_buffer = g.input('rap_tail_buffer','Reference dA-tailing reaction buffer',K.CONDITION,source=kit_source)
    tailed = g.product('rap_library_tailed','Reference duplex with opposing 3′ dA overhangs',
                       K.MOLECULAR,state=dA_tailed_scene(EndPreparedDuplex(Construct([fragment]),
                           five_prime_phosphate=None,overhang_inferred=True)),inferred=True)
    g.react('tail_library_ends','INFERRED — add 3′ dA ends',S.TAILING,
            ((repaired,R.TEMPLATE),(tail,R.CATALYST),(tail_buffer,R.CONDITION)),(tailed,),source=kit_source)
    tailed = clean(g,'rap_tailed_cleanup',tailed,'INFERRED — recover the dA-tailed DNA before ligation',state=tailed.state)
    adapter = g.input('rap_barcoded_adapter','Study DNA barcoded adapter stock supplied separately from the library enzyme mix',
                      K.ADAPTER,source=library_source)
    ligase = g.input('rap_library_ligase','Reference DNA ligase for adaptor attachment',K.CATALYST,source=kit_source)
    library_precursor = Scene.duplex([fragment], label='Duplex interior of the barcode-adapter ligation product')
    library_precursor.note('top', 'Barcode-bearing adapters flank the insert. Their exact '
                                 'sequence, registration and sealed ends remain open.')
    adapted = g.product('rap_adapted_library','Adapter-ligated genomic library precursor',
                        K.MOLECULAR,state=library_precursor)
    g.react('ligate_barcoded_adapter','Ligate the study barcoded adapters',S.LIGATION,
            ((tailed,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.unavailable(
                'The study names barcoded adapters. The E6240 reference supports dA-tailed '
                'substrate ends. Native adapter strands and junctions remain open.', tailed.state),
            source=library_source+'; '+kit_source)
    recovered = clean(g, 'rap_adapted_cleanup', adapted,
                      'INFERRED — recover the ligated DNA before enrichment',
                      state=adapted.state)
    fwd = g.input('rap_pcr_forward','Study forward library PCR primer class',K.OLIGO)
    rev = g.input('rap_pcr_reverse','Study reverse library PCR primer class',K.OLIGO)
    polymerase = g.input('rap_pcr_polymerase','Library amplification polymerase class',K.CATALYST)
    near, far = role('Adapter-associated end A'), role('Adapter-associated end B')
    library_duplex = Scene.duplex([near, fragment, far], on=fragment.name,
                                  unpaired=(near.name + "'", far.name + "'"),
                                  label='Representative amplified RAP DNA duplex')
    library_duplex.note('top', 'The printed protocol places sample identifiers on the adapter stock. '
                        'Their sequences, placement within the end regions and index reads remain open.')
    x = g.product('dna_library_product','Amplified barcoded RAP DNA library',
                  K.LIBRARY,state=library_duplex,inferred=True)
    g.react('dna_library','Amplify the RAP genomic library for 10–16 cycles',S.PCR,
            ((recovered,R.TEMPLATE),(fwd,R.STRUCTURAL),(rev,R.STRUCTURAL),(polymerase,R.CATALYST)),(x,),
            geometry=PCRGeometry.unavailable(recovered.state,reason='The DNA supplement places the study barcodes on the adapters. Table S5 primers are specific to RAP RNA sequencing; DNA primer stocks and occupied sites remain open.'),
            source=library_source)
    g.declare_reviewed_scope(('rap_barcoded_adapter','dna_library',fwd.id,rev.id,polymerase.id),library_source)
    g.declare_reviewed_scope((repair.id,'repair_library_ends','rap_repaired_cleanup_condition',
                              'rap_repaired_cleanup',tail.id,tail_buffer.id,'tail_library_ends',
                              'rap_tailed_cleanup_condition','rap_tailed_cleanup',ligase.id,
                              'ligate_barcoded_adapter','rap_adapted_cleanup_condition',
                              'rap_adapted_cleanup'),kit_source)
    loaded = g.product('loading_selected', 'Selected DNA sequencing library fraction',
                       K.LIBRARY, state=x.state)
    rest = g.product('loading_remainder', 'Untransferred DNA library preparation',
                     K.MOLECULAR, state=x.state)
    g.react('loading', 'Allocate the selected DNA library fraction for sequencing', S.SPLIT,
            ((x, R.TEMPLATE),), (loaded, rest), changes_molecule=False, source=library_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'The untransferred library stock has no assigned fate.'))
    peers = g.input('peer_rap_libraries','Other adapter-barcoded RAP libraries for the multiplexed run',
                    K.LIBRARY,source=library_source)
    pooled = g.product('pooled_rap_library', 'Multiplexed RAP DNA sequencing pool',
                       K.LIBRARY, state=loaded.state)
    g.react('pool_rap_libraries','Pool the barcoded RAP DNA libraries',S.POOL,
            ((loaded,R.TEMPLATE),(peers,R.TEMPLATE)),(pooled,),changes_molecule=False,source=library_source)
    device = g.input('rap_hiseq', 'Illumina HiSeq', K.CONDITION, source=library_source)
    submitted = g.product('submitted_rap_library', 'RAP DNA library pool submitted for sequencing',
                          K.LIBRARY, state=pooled.state)
    g.react('submit_rap_library', 'Submit the multiplexed pool to the HiSeq', S.GENERIC,
            ((pooled, R.TEMPLATE), (device, R.CONDITION)), (submitted,),
            changes_molecule=False, source=library_source)
    g.declare_reviewed_scope(('loading', peers.id, 'pool_rap_libraries', device.id,
                              'submit_rap_library', submitted.id),
                             library_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 25, 'Read 2': 25},
        deposited_reads=(DepositedReadLayout('SRR850654', (('Read 1', 25), ('Read 2', 25)),
                                              RAP_DNA_DEPOSIT),),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='The RAP DNA sequencing section specifies Illumina HiSeq 2×25 acquisition and '
                   'alignment to mouse mm9. The 25-base paired MiSeq reads in the preceding section '
                   'come from the separate RAP RNA libraries. Index acquisition and primer landing sites remain open.',
    ))
    g.declare_reviewed_scope((cells.id,), 'Engreitz et al. Supporting Materials, ES cell lines and Female ES cell differentiation time course')
    g.add_source_item(SourceItem('pending','Study-era kit revision and native adapter/primer assembly',
                                 'The deposited 2013 Science supplement now identifies the NEB master-mix set, '
                                 'barcoded adapter ligation, 10–16 amplification cycles and HiSeq PE25. '
                                 'The kit revision, actual barcoded stock and native contacts remain open.'))
    return g

PAGE_FILE = 'rap-dna.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['submitted_rap_library']
    start = graph.materials['isolated_dna_library_input']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('rap_library_repaired', 'INFERRED — make blunt DNA ends',
         'The end-repair reference retains the same duplex interior selected from the released sample.'),
        ('rap_library_tailed', 'INFERRED — add opposing 3′ dA overhangs',
         'The end-preparation reference supports one overhang on each strand. The study ends remain open.'),
        ('rap_adapted_library', 'Ligate the study barcoded adapters',
         'The selected product retains the DNA duplex. The adapter arms and sealed junctions remain open.'),
        ('submitted_rap_library', 'Amplify and pool the barcoded DNA library',
         'Both mates align to genomic DNA. The pool also contains physically separate libraries.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    workflow = workflow_from_protocol_graph(
        graph, 'submitted_rap_library', stop_steps=frozenset(('recover_released_dna',)),
    )
    probe_workflow = workflow_from_protocol_graph(graph, 'probe_preparation_kept')
    return "\n".join((
        head('RAP-DNA library preparation'), '<main class="wrap"><h1>RAP-DNA library preparation</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates sequence genomic DNA recovered with endogenous Xist. The matched female '
        'F1 2-1 48-hour sample has two 25-base deposited reads on HiSeq 2000. '
        'The sample barcode is supplied by the library adapters. Index acquisition remains open.</p>',
        read_spec_table((read_spec(read, plan.read_lengths[read], 'Genomic insert for mm9 alignment', plan.read_uses[read])
                         for read in plan.acquired_roles), plan.limitation),
        deposited_read_layouts(plan, 'F1 2-1, 48 hours'),
        info(
            'INFERRED — the E6240 protocol for user-supplied adapters supports the terminal end '
            'class and ligation cleanup. Study barcoded adapters, seals and PCR contacts remain open.'
        ),
        info(
            'The deposited Supporting Materials identify the female ES cell line as F1 2-1 '
            'in the cell-line and differentiation sections. The data-analysis text and '
            'Table S6 use F1 1-2. This schematic follows the explicit cell-line description. '
            'The naming discrepancy leaves the exact correspondence to the Table S6 rows open.'
        ),
        '<h2>From released DNA to the sequenced library</h2>', workflow_panel(retained),
        '<details><summary>Full genomic DNA library preparation and pooled loading</summary>',
        workflow_panel(workflow), '</details>',
        '<details><summary>Independent Xist capture probe preparation</summary>',
        workflow_panel(probe_workflow), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=AntisenseRNAProbe('AUGCUU',(1,4));relation=p.capture_association('dna','rna')
    c('AntisenseRNAprobecomputesRNAcomplement',p.target_reference(),'AAGCAU')
    c('CapturedoesnottransferprobeBiotinontoDNA',relation['dna_direct_biotin'],())
    c('RNAprobehasselectedmodifieduridines',relation['probe_biotin_u'],(1,4))
    try:AntisenseRNAProbe('ATGC',());bad=False
    except ValueError:bad=True
    c('OriginalRAPRNAprobecannotbesilentlyreplacedbyDNA',bad,True)
    try:AntisenseRNAProbe('ACGU',(0,));bad=False
    except ValueError:bad=True
    c('BiotinUTPmarkmustidentifyU',bad,True)
    g=protocol_graph();c('Primarycellsarenotpre-crosslinked',g.materials['cells'].kind,K.BIOLOGICAL)
    c('The recovered genomic insert survives end repair, adapter ligation and amplification',
      tuple(next(segment for segment in g.materials[material].state.strands['top'].segs
                 if segment.name == 'Recovered genomic insert')
            for material in ('rap_library_repaired', 'rap_adapted_library', 'dna_library_product')),
      (g.materials['isolated_dna_library_input'].state.strands['top'].segs[0],) * 3)
    c('DSGisactualmolecularcontributor',g.materials['dsg_reagent'].kind,K.MOLECULAR)
    c('FragmentationhasactualTURBODNasecatalyst',g.steps['sonicate'].inputs[1].material,'sonicate_enzyme')
    c('ProteinaseKisactualcatalyst',g.steps['proteinase_release'].inputs[1].material,'proteinase_release_enzyme')
    c('IVTconsumessamepreparedbiotinUTP',g.steps['probe_ivt'].inputs[1].material,'biotin_utp')
    c('Published probe-template DNase precedes the RNeasy cleanup',
      g.steps['probe_preparation'].inputs[0].material, 'probe_after_dnase')
    c('RAP amplification consumes the recovered barcoded adapter ligation product',
      (g.steps['rap_adapted_cleanup'].inputs[0].material,
       g.steps['dna_library'].inputs[0].material),
      ('rap_adapted_library', 'rap_adapted_cleanup_kept'))
    c('PreclearbeforeRNAhybridization',g.steps['hybridize'].inputs[0].material,'precleared')
    c('2013releaseusesPKnot2014RNaseH','proteinase_release' in g.steps and 'rnaseh_elute' not in g.steps,True)
    q=Source(sources_root()/'rap-dna__10.1126+science.1237973'/'source_pdf_61caebc669c26ad8bbc5.pdf.txt','get_sources --slugs rap-dna__10.1126+science.1237973; exactcoordinator-declaredfirstpartyPDF')
    if have(c,q,label='publishedfinal'):
        t=q.path.read_text();c('FinalpublishedRNAprobe/pairedreadsource','antisense RNA' in t and '25-bp paired-end' in t and 'proteinase K' in t,True)
    c.report()
if __name__=='__main__':selftest()
