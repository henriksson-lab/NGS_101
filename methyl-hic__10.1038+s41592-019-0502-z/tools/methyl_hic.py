"""Li2019 bulk Methyl-HiC native protocol; study adapters remain source-bounded."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,complement_segments,feature
from restriction import DPNII,Digest
from protocol_model import role
from endprep import EndPreparedDuplex,dA_tailed_scene
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as R,StepKind as K,Terminal,Disposition,SequencingPlan
import seqprimers as sp
TITLE='Methyl-HiC — bulk chromatin contacts and DNA methylation'
NOTES='01_methyl-hic.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-019-0502-z">Li et al., Nature Methods2019</a>, Methods Methyl-HiC and published MOESM1 bulk protocol. Single-cell Adaptase and WGBS controls are distinct routes.'
SUMMARY = ('Paired reads map the genomic contact and report CpG methylation through '
           'C/T calls in the amplified library. The bulk preparation references a '
           '2×100 setting. Actual read lengths and index acquisition remain unassigned.')
CAVEAT='The compatible 3′ dT adapter end is inferred from bulk dA-tailing. Native indexed adapter strands, methylation/protection and PCR-primer sequences remain unassigned; no canonical TruSeq shell or8nt index is substituted. The main article names DpnII and published MOESM1 Biotin Fill-in step1 likewise says inactivateDpnII; the older MboI wording was not this published original and is not an active source conflict. Bulk conversion recovery remains a real source boundary: main Methods say purified convertedDNA, whereas MOESM1 pools column eluate and beads before PCR. The graph retains mixed original/copy/lambda classes with exact component recovery unassigned. Source conversion does not turn the physical pre-PCR U substrate directly into T, and PCR does not copy biotin/methylation modifications.'
DIGEST=Digest(DPNII,'X'*16,'X'*16)
FILLED=DIGEST.fill_in(biotin_base='A')
INDEX=feature('methyl_hic_index','sample_index','unknown',note='native adapter index member/count/width unassigned')
SEQ_PRIMERS=()
BULK_READ_NT=100
def contact_product():
 return Construct([role('locus A; native methylation/extent unassigned'),Segment('DpnII filled contact junction',FILLED.junction),role('locus B; native methylation/extent unassigned')],name='bulk DpnII contact reference')
def contact_scene():
 parts=list(contact_product());sc=Scene();sc.strand('top',parts,label='original genomic/copy fill strand; biotin-dA at junction positions'+str(FILLED.junction_biotin_top))
 bottom=complement_segments(parts);sc.anneal('bottom',bottom,to='top',pair=(bottom[0].name,parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label='opposite original strand; drawn biotin-dA positions'+str(FILLED.junction_biotin_bottom));return sc

def restriction_scene():
 sc=Scene()
 for key in ('left','right'):
  body=role(key+' fragment body; native methylation retained')
  sc.strand(key,[Segment(key+'5′GATC','GATC'),body],label='DpnII cohesive end',mod5='p')
  opp=complement_segments([body]);sc.anneal(key+' opposite',opp,to=key,pair=(opp[0].name,body.name),unpaired=(opp[0].name,),label='recessed3′OH')
  sc.overhang(key,key+'5′GATC',polarity='5-prime',owner='substrate',text='DpnII5′GATC')
 return sc

def adapted_scene(tailed):
 *insert, tail = tailed.strands["top"].segs
 left = role("native adapter end A; protection unassigned")
 right = role("native indexed adapter end B", molecular_feature=INDEX)
 donor = Segment("adapter-derived dT", "T", inferred=True)
 sc = Scene()
 sc.strand("adapted contact", [left, donor, *insert, tail, right],
           label="Representative ligated original contact strand")
 sc.junction("adapted contact", donor.name, insert[0].name, "inferred ligation")
 sc.junction("adapted contact", tail.name, right.name, "inferred ligation")
 sc.strand("other originals", [role("opposite native strands and off-target products")],
           label="Independent source mixture; opposing end assembly unresolved")
 return sc

def converted_scene(retained):
 sc = Scene()
 parent = retained.strands['adapted contact']
 converted_parts = [
  Segment(part.name + ' after conversion', part.top.replace('C', 'U'),
          inferred=True, note='Selected unmethylated junction, with physical deoxyuridine')
  if part.name == 'DpnII filled contact junction' else part
  for part in parent.segs
 ]
 sc.strand('contact', converted_parts, label='INFERRED — converted contact-bearing single strand')
 sc.strand('lambda control', [role('independent converted lambda DNA with the same adapter preparation')],
           label='Separate conversion-control population')
 sc.strand('conversion residuals', [
  role('possible protected cytosines, incompletely converted or damaged originals')
 ], label='Other conversion outcomes and original material')
 return sc

def final_library():
 return Construct([role('native primer-derived end A'),role('contact sequence; original methylation readout C/T, native junction conversion classes'),role('native sample-index-bearing end B',molecular_feature=INDEX)],name='Methyl-HiC native amplified endpoint')
FINAL_LIBRARY=final_library()
FINAL_CAPTION='Native source-limited daughter library; C/T is amplified readout, not the physical U-bearing substrate. No generic index width assigned.'
SEQUENCING_INTRO='Main Methods: paired-end HiSeq2500/4000, at least50% balanced libraries/PhiX for converted preparations. Supplement bulk sonication says for PE2×100; source-specific index acquisition remains unassigned.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SHOW_READ_CONTENT=False
READ_SPECS=(sp.read_spec('Read 1','unassigned','paired-end; bulk preparation PE2×100 reference does not establish acquired cycles','include'),sp.read_spec('Read 2','unassigned','paired-end opposite converted contact arm; acquired cycles unassigned','include'),sp.read_spec('Index 1 (i7)','unassigned','Native sample-index acquisition unassigned','undetermined'),sp.read_spec('Index 2 (i5)','unassigned','Native index acquisition unassigned','undetermined'))
def daughter_scene(converted):
 parent = converted.strands['contact']
 junction_index = next(i for i, part in enumerate(parent.segs)
                       if part.name == 'DpnII filled contact junction after conversion')
 genomic_a, junction, genomic_b = parent.segs[junction_index - 1:junction_index + 2]
 copied_junction = Segment('Copied DpnII contact junction', junction.top.replace('U', 'T'),
                           inferred=True, note='Selected conversion outcome represented in DNA')
 regions = [role('native primer-derived end A'),
            genomic_a, copied_junction, genomic_b,
            role('native sample-index-bearing end B', molecular_feature=INDEX)]
 sc = Scene.duplex(regions, label='INFERRED — copied contact class',
                    unpaired=tuple(part.name + "'" for part in regions if part.is_role_token()))
 sc.strand('lambda daughter', [role('normal DNA lambda control copies; same native adapter class')],
           label='Independent control daughter population')
 for strand in converted.strands.values():
  sc.strand(strand.name, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
            label="Possible original carryover: " + strand.label)
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def out(i,l,state=None,k=M.MOLECULAR):return g.product(i,l,k,state=state)
 def op(i,l,kind,x,reagents,state,geometry=None):
  y=out(i+'_out',l,state);g.react(i,l,kind,((x,R.TEMPLATE),*reagents),(y,),geometry=geometry);return y
 def wash(i,label,x,state=None):
  select=inp(i+'_selection',label,M.SELECTION);y=out(i+'_out',label+' retained fraction',state or x.state,x.kind);w=out(i+'_waste','physical removed fraction',k=M.WASTE)
  g.react(i,label,K.CLEANUP,((x,R.TEMPLATE),(select,R.SELECTION)),(y,w));g.discard(w,'Physical source recovery fraction; class-specific purity unassigned.');return y
 sample=g.input('sample','fixed/permeabilized bulk nuclei; main1%formaldehyde10min and MOESM1 nuclei isolation/SDS',M.BIOLOGICAL,state=Scene.duplex([role('chromosomal DNA; native methylation retained')],label='fixed genomic DNA',unpaired=("chromosomal DNA; native methylation retained'",)),primary=True)
 enz=inp('dpnii','DpnII100U overnight37°C',M.CATALYST);x=op('digest','Digest fixed nuclei',K.DIGESTION,sample,((enz,R.CATALYST),),restriction_scene())
 heat=inp('heat','published MOESM1 DpnII inactivation65°C20min then cool');x=op('heat_inactivate','Heat-inactivate DpnII',K.THERMAL_TREATMENT,x,((heat,R.CONDITION),),x.state)
 fill=inp('klenow_fill','Klenow plus biotin-14-dATP/dCTP/dGTP/dTTP;37°C90min',M.CATALYST)
 x=op('fill','Fill5′GATC to blunt biotin ends',K.EXTENSION,x,((fill,R.CATALYST),),Scene.duplex([role('independent filled blunt restriction fragments; source GATC/biotin-dA extension')],label='filled fragment reference',unpaired=("independent filled blunt restriction fragments; source GATC/biotin-dA extension'",)))
 lig=inp('contact_ligase','T4 DNA ligase RT4h',M.CATALYST);x=op('contact_ligation','In-situ proximity ligation',K.PROXIMITY_LIGATION,x,((lig,R.CATALYST),),contact_scene())
 pk=inp('pk','ProteinaseK/SDS55°C30min;NaCl68°Covernight',M.CATALYST);x=op('reverse_crosslinks','Reverse crosslinks',K.DEPROTEINIZATION,x,((pk,R.CATALYST),),x.state)
 aliquots = tuple(out(f'precipitation_input_{n}', f'DNA aliquot {n}', x.state)
                  for n in (1, 2))
 g.react('split_for_precipitation', 'Split the post-reversal sample into two aliquots',
         K.SPLIT, ((x, R.TEMPLATE),), aliquots, changes_molecule=False)
 suspended = []
 for n, aliquot in enumerate(aliquots, 1):
  prefix = f'precipitate_{n}'
  precipitant = inp(prefix + '_reagents', 'Ethanol and sodium acetate', M.SELECTION)
  pellet = out(prefix + '_pellet', f'DNA pellet {n}', aliquot.state)
  liquid = out(prefix + '_supernatant', f'Precipitation supernatant {n}')
  g.react(prefix, f'Recover DNA pellet {n}', K.CLEANUP,
          ((aliquot, R.TEMPLATE), (precipitant, R.SELECTION)), (pellet, liquid))
  g.mark_terminal(Terminal(liquid.id, Disposition.STORED, 'Source keeps this supernatant on ice.'))
  ethanol = inp(prefix + '_ethanol', '70% ethanol')
  suspension = out(prefix + '_suspended', f'DNA pellet {n} suspended in ethanol', pellet.state)
  g.react(prefix + '_suspend', f'Suspend pellet {n} in ethanol', K.GENERIC,
          ((pellet, R.TEMPLATE), (ethanol, R.CONDITION)), (suspension,), changes_molecule=False)
  suspended.append(suspension)
  g.declare_reviewed_scope((prefix, precipitant.id, prefix + '_suspend', ethanol.id),
                           'Supplementary Note, DNA Precipitation, steps 2–6')
 pooled = out('pooled_ethanol_suspensions', 'Pooled DNA pellet suspensions', x.state)
 g.react('pool_precipitated_dna', 'Pool the two ethanol suspensions', K.POOL,
         tuple((fraction, R.TEMPLATE) for fraction in suspended), (pooled,))
 x = wash('precipitate', 'Recover the pooled pellet, wash again and dissolve in Tris', pooled)
 g.declare_reviewed_scope(('split_for_precipitation', 'pool_precipitated_dna'),
                          'Supplementary Note, DNA Precipitation, steps 2–8')
 son=inp('sonication','Covaris~400bp; bulk PE2×100 reference');x=op('sonicate','Shear contact DNA',K.FRAGMENTATION,x,((son,R.CONDITION),),x.state)
 x=wash('spri','1×SPRI cleanup',x)
 beads=inp('beads','MyOneT1 streptavidin RT15min',M.SELECTION);bound=out('captured','biotin-enriched bead fraction',x.state);background=out('background','retained optional methylation background-control supernatant',k=M.MOLECULAR)
 g.react('capture','Capture biotin DNA; retain optional background',K.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,background));g.mark_terminal(Terminal(background.id,Disposition.STORED,'Source optionally ethanol-precipitates capture supernatant for separate control; downstream route outside scope.'))
 x=wash('capture_wash','Two55°C TWB washes and ligase-buffer exchange',bound)
 repair=inp('end_repair_mix','T4PNK/T4DNApolymerase/Klenow+dNTPs RT30min',M.CATALYST)
 blunt = list(contact_product())
 repaired = Scene.duplex(blunt, label="Representative blunt duplex with internal biotin linkage",
                         unpaired=tuple(part.name+"'" for part in blunt if part.is_role_token()))
 x=op('end_repair','Repair ends/remove biotin from unligated ends',K.END_REPAIR,x,((repair,R.CATALYST),),repaired)
 x=wash('repair_wash','Source TWB washes and buffer2 exchange',x)
 tail=inp('tail_mix','Klenow exo−/dATP37°C30min',M.CATALYST);tailed=dA_tailed_scene(EndPreparedDuplex(contact_product(),five_prime_phosphate=True,three_prime_overhang='A'),label='dA-tailed original contact fragments')
 x=op('da_tail','Add3′dA ends',K.TAILING,x,((tail,R.CATALYST),),tailed);x=wash('tail_wash','TWB washes and QuickLigation buffer exchange',x)
 split=inp('control_split','optional10/40 split to conventionalHiC versus bisulfiteHiC; different adapterindexes');selected=out('bisulfite_aliquot','retained bisulfite aliquot',x.state);ctrl=out('normal_hic_control','optional normalHiC aliquot',x.state)
 g.react('control_partition','Optional physical10/40 control split',K.PARTITION,((x,R.TEMPLATE),(split,R.CONDITION)),(selected,ctrl));g.mark_terminal(Terminal(ctrl.id,Disposition.STORED,'Optional normalHiC control branch outside selected bulk methylation library; not destroyed.'))
 adapter_geometry = reported_adapter_end(
     'Bulk Methyl-HiC indexed adapter', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', substrate_scenes=(selected.state,), inferred=True,
     statement='INFERRED — the bulk protocol ligates indexed Illumina adapters to dA-tailed DNA. '
               'The compatible 3′ dT, adapter arms and protection remain source-limited.')
 ad=inp('adapter','Native indexed Illumina adapter; exact strands and protection unassigned',
        M.ADAPTER,state=adapter_geometry.scenes[0])
 al=inp('adapter_ligase','DNAQuickLigase RT15min',M.CATALYST)
 x=op('adapter_ligation','INFERRED — ligate compatible adapters before conversion',K.LIGATION,
      selected,((ad,R.STRUCTURAL),(al,R.CATALYST)),adapted_scene(selected.state),adapter_geometry)
 x=wash('adapter_wash','TWB washes/Tris resuspension20µl',x)
 lam=inp('lambda','0.5%same-adapter-ligated unmethylated lambda; independent molecules',M.MOLECULAR);bs=inp('bisulfite','EZDNA Methylation-Gold kit native conversion',M.CONDITION)
 x=op('convert','Bisulfite-convert on beads with lambda spike',K.CHEMICAL_CONVERSION,x,((lam,R.SPIKE_IN),(bs,R.CONDITION)),converted_scene(x.state))
 supernatant=out('conversion_supernatant',
                 'Converted supernatant transferred to the column; selected indexed DNA class shown',
                 x.state)
 bead_state = Scene()
 bead_state.strand('bead fraction', [role('Retained bead-associated material; molecular composition unassigned')])
 retained_beads=out('conversion_beads','Retained beads from the same bisulfite reaction',bead_state)
 g.react('separate_conversion','Separate post-conversion supernatant and bead fractions',
         K.SPLIT,((x,R.TEMPLATE),),(supernatant,retained_beads),changes_molecule=False)
 column=inp('conversion_recovery_conditions','Purification column for converted supernatant',M.SELECTION)
 eluate=out('conversion_eluate','Eluate recovered from the transferred supernatant',supernatant.state)
 excluded=out('conversion_column_waste','Excluded conversion-column workup fractions',k=M.WASTE)
 g.react('recover_conversion_eluate','Purify the transferred supernatant on the column',
         K.CLEANUP,((supernatant,R.TEMPLATE),(column,R.SELECTION)),(eluate,excluded))
 g.discard(excluded,'Excluded by physical column workup; exact class-specific recovery remains open.')
 bead_buffers=inp('conversion_bead_buffers','Supplement binding, wash and dephosphorylation buffers for beads')
 treated=out('treated_conversion_beads','Treated bead preparation for recombination',retained_beads.state)
 g.react('treat_conversion_beads','Treat the retained bead fraction with the named buffers',
         K.GENERIC,((retained_beads,R.TEMPLATE),(bead_buffers,R.CONDITION)),(treated,),
         changes_molecule=False)
 pooled_state=Scene()
 for fraction in (eluate, treated):
  for strand in fraction.state.strands.values():
   pooled_state.strand(strand.name, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
                       label=strand.label)
 y=out('purified_converted','Recombined column eluate and treated beads',pooled_state)
 g.react('conversion_recovery','Recombine the recovered eluate and beads before PCR',
         K.POOL,((eluate,R.TEMPLATE),(treated,R.TEMPLATE)),(y,),changes_molecule=False)
 x=y
 f=inp('forward','TruSeq-named forward primer; native sequence unassigned',M.OLIGO,
       Construct([role("source forward primer region")]))
 r=inp('reverse','TruSeq-named reverse primer; native extent/member unassigned',M.OLIGO,
       Construct([role("source reverse primer region; contribution to the index unassigned")]))
 mix=inp('pcr_master_mix','KAPA HiFi HotStart Uracil+ ReadyMix (KK2802)',M.MOLECULAR)
 pol=g.product('pcr_polymerase','Polymerase in the supplied ReadyMix',M.CATALYST)
 mix_components=g.product('pcr_mix_components','Other components in the same ReadyMix',M.MOLECULAR)
 g.react('pcr_mix_inventory','Identify co-present ReadyMix contributions',K.GENERIC,
         ((mix,R.TEMPLATE),),(pol,mix_components),changes_molecule=False,source=SOURCE)
 g.declare_reviewed_scope((mix.id,'pcr_mix_inventory'),SOURCE)
 amp=out('amplified','normal daughterDNA and possible original/control carryover',daughter_scene(x.state),M.LIBRARY)
 g.react('library_pcr','Uracil-tolerant PCR on actual converted SS substrates',K.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pol,R.CATALYST),(mix_components,R.STRUCTURAL)),(amp,),geometry=PCRGeometry.unavailable(x.state,reason='PCR receives the recombined bead preparation and column eluate directly. The converted strands are single-stranded; the bulk supplement names TruSeq primers but neither gives the ordered primer arms nor establishes retained adapter protection. The single-cell Adaptase branch cannot supply these contacts.'))
 x=wash('size_selection','AMPure double0.6–0.15 selection mainly400–700bp',amp)
 g.sequence(x,SequencingPlan(library=Construct(x.state.strands['top'].segs),primers=(),acquired_roles=('Read 1','Read 2'),limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(('sample','dpnii','digest','heat','heat_inactivate','klenow_fill','fill','contact_ligase','contact_ligation','pk','reverse_crosslinks','precipitate','precipitate_selection','sonication','sonicate','spri','spri_selection','beads','capture','capture_wash','capture_wash_selection','end_repair_mix','end_repair','repair_wash','repair_wash_selection','tail_mix','da_tail','tail_wash','tail_wash_selection','control_split','control_partition','adapter','adapter_ligase','adapter_ligation','adapter_wash','adapter_wash_selection','lambda','bisulfite','convert','separate_conversion','conversion_recovery_conditions','recover_conversion_eluate',
                          'conversion_bead_buffers','treat_conversion_beads','conversion_recovery','forward','reverse','pcr_polymerase','library_pcr','size_selection','size_selection_selection','size_selection_out'),SOURCE)
 return g.require_publishable()
