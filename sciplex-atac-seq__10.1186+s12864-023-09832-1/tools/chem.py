"""Native published two-level sciPlex-ATAC graph; independent hash/DNA classes."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from protocol_model import role
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import nextera as nx
import seqprimers as sp
TITLE='sciPlex-ATAC-seq — native two-level route'
NOTES='01_sciplex_atac_seq.html'
SOURCE='Booth et al., <a href="https://doi.org/10.1186/s12864-023-09832-1">BMCGenomics2023 Methods169–197/247–271 and published SupplementaryTable4</a>; linked author two-level protocol, printedID87966, modified4Oct2023.'
SUMMARY='Sample hashes are independent DNA oligos retained in nuclei; extended capture molecules and tagmented genomic DNA receive independent first-well components before common PCR-well indexing and separate gel recovery.'
CAVEAT=('Selected published two-level route; the three-level experiment is distinct and outside this graph. <b>Published/linked-source discrepancies:</b> published Methods179 prints TTT+TTT…TTTVN and defines + as LNA on the following base (nine modified Ts after the initial unmodified T3); linked author protocol ID87966 pp3–4 prints unmodified T30VN. The graph uses the published formulation; sample-specific choice is unassigned. Published Methods197 uses hash199bp/ATAC~200–3000bp; linked protocol step8 uses~200bp/300–1200bp. The published windows and separate Nucleospin eluates (50 µL ATAC, 25 µL hash) are modeled. Linked protocol step 8 uses Zymoclean and states 50 µL EB. Its post-extraction Qubit measurement is shown as inferred on each published gel eluate. Published sequencing Methods261 assigns hashRead1 toUMI+PCRP5index andIndex2 to capture-well index; the printed capture oligo instead places its own wellindex afterUMI at a compatibleR1 site, with PCRP5index atIndex2. The source run lengths are retained without assigning these disputed cycles to a molecular barcode. The illustrated hash extension retains the copied S7 handle and hash ID for a representative full copy. Separate reference views show local Nextera handle contacts on copied hash and ATAC molecules. The ordered hash copy reference starts from the conditional extended capture strand; traversal of the physical LNA and VN junction remains unverified. Complete PCR-primer strands and first-cycle ATAC gap geometry remain unassigned.')
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE=''
SEQUENCING_ENDING='Separate native ATAC and hash libraries: ATACcustomR1/R2=51, I1=8+27dark+10, I2=10+21dark+8 (18 acquired bases each); hashstandardR1=18,R2≥16,I1/I2=10. Physical barcode identity and acquired-cycle assignment remain separate; the published hashR1/I2 assignment is disputed as described above.'
HASH=feature('sample_hash','sample_index','whitelist',whitelist='Booth2023 publishedTable3 sample-hash identities',note='independent hashDNA, not a genomic insert segment')
UMI=feature('hash_umi','umi','random')
CAPTURE_WELL=feature('capture_well','cell_barcode','whitelist',group='first_well',part='capture',whitelist='source96firstwell capture oligos; exactmemberunassigned')
N5=feature('tn5_n5','cell_barcode','whitelist',group='first_well',part='n5',whitelist='sourceTable4 N5 plate8members')
N7=feature('tn5_n7','cell_barcode','whitelist',group='first_well',part='n7',whitelist='sourceTable4 N7 plate12members')
P5=feature('pcr_p5','cell_barcode','unknown',group='pcr_well',part='p5',note='sourcePCR-well coordinate; full orderedprimerunassigned')
P7=feature('pcr_p7','cell_barcode','unknown',group='pcr_well',part='p7',note='sourcePCR-well coordinate; full orderedprimerunassigned')
HASH_PREFIX=nx.ADAPTOR_S7
CAPTURE_PREFIX=nx.ADAPTOR_S5
CAPTURE_T30_WRITTEN='+'.join(['TTT']*10)
P5_I5_1_TRANSFERRED='TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
P7_I7_1_TRANSFERRED='GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'
TN5ME_REV=nx.ME_RC
CUSTOM_R1='GCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
CUSTOM_R2='CACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'
CUSTOM_I1='CTGTCTCTTATACACATCTGAGGCGGAGACGGTG'
CUSTOM_I2='CTGTCTCTTATACACATCTGCCGTCCTCGATCGC'
CUSTOM_SEQ_PRIMERS=tuple(sp.custom(role_,name,seq,SOURCE) for role_,name,seq in [('Read 1','sourcecustomR1',CUSTOM_R1),('Read 2','sourcecustomR2',CUSTOM_R2),('Index 1 (i7)','sourcecustomI1',CUSTOM_I1),('Index 2 (i5)','sourcecustomI2',CUSTOM_I2)])
# Declared as a source oligo inventory: no exact native final molecule is claimed
# on which to assign these sequencing-primer landing sites.

def hash_parts():return [Segment('hash prefix',HASH_PREFIX),Segment('sample hash','N'*10,placeholder=True,feature=HASH),Segment('sourceBanchor','B',placeholder=True),Segment('hash polyA30','A'*30)]
def capture_parts():return [Segment('capture prefix',CAPTURE_PREFIX),Segment('hash UMI','N'*8,placeholder=True,feature=UMI),Segment('capture-well index','N'*10,placeholder=True,feature=CAPTURE_WELL),Segment('capture T30','T'*30,note='publishedphysicalLNA atT4,7,10,13,16,19,22,25,28'),Segment('capture VNanchor','VN',placeholder=True)]
def extended_capture_parts():
    """Representative full copy of the documented hash ID and upstream handle."""
    handle, barcode, *_ = hash_parts()
    return [
        *capture_parts(),
        role("capture-anchor junction unresolved"),
        Segment("copied sample hash", barcode.top, placeholder=True, inferred=True, feature=barcode.feature),
        Segment("copied S7 hash handle", revcomp(handle.top), inferred=True),
    ]



def hash_capture_copy_reference():
    """Track the known terminal region of a conditional S7-initiated copy."""
    template = Construct(
        extended_capture_parts()[-2:],
        name="Conditional hash-capture strand, terminal window")
    primer = Construct([Segment("S7 annealing arm", nx.S7, inferred=True)],
                       name="S7 arm of the indexed Nextera P7 primer")
    return PrimerExtension(
        template, primer, len(nx.S7),
        "The S7 arm can pair to the copied S7 handle on a full capture extension. "
        "The ordinary DNA copy shown here stops at the edge of the modeled window, "
        "before the unresolved VN junction and LNA tract. The complete indexed primer "
        "and the actual first-cycle product remain unverified.")

def nextera_handle_contacts(template, statement):
    return PCRGeometry.exact(
        template, PCRPrimer('Reference S5 annealing arm', nx.S5, len(nx.S5)),
        PCRPrimer('Reference S7 annealing arm', nx.S7, len(nx.S7)),
        statement=statement)



def oligo_state(label,parts):
 sc=Scene();sc.strand('oligo',parts,label=label);return sc

def loading_scene():
 sc=Scene()
 for key,seq,offset,f in [('N5',P5_I5_1_TRANSFERRED,21,N5),('N7',P7_I7_1_TRANSFERRED,27,N7)]:
  me_start=len(seq)-len(nx.ME)
  sc.strand(key,[Segment(key+'outer',seq[:offset]),Segment(key+'index',seq[offset:offset+8],feature=f),Segment(key+'extendedME',seq[offset+8:me_start]),Segment(key+'ME',seq[me_start:])],label='representative transferred'+key)
  sc.anneal(key+'nontransfer',[Segment(key+'MErev',TN5ME_REV)],to=key,pair=(key+'MErev',key+'ME'),label='5Pnontransfer',mod5='p')
 return sc

def state(*,hashed=False,captured=False,extended=False,tagged=False,copied=False,atac_only=False,hash_only=False,carried_originals=True):
 sc=Scene()
 if copied:
  if not hash_only:
   sc.strand('ATAC daughterclass',[role('indexed ATAC daughterDNA; native complete primer ends/gap completion unassigned')],label='independent genomic daughterDNA')
   sc.strand('ATAC identifiers',[role('N5 barcode inventory',molecular_feature=N5,length_bp=8),role('N7 barcode inventory',molecular_feature=N7,length_bp=8)],label='unplaced ATAC firstwell identifiers; not a joined free molecule')
  if not atac_only:
   sc.strand('hash daughterclass',[role('hash-derived ordinary DNA daughters; native ends/anchor junction unassigned')],label='independent hash-derived daughterDNA')
   sc.strand('hash identifiers',[role('samplehash inventory',molecular_feature=HASH,length_bp=10),role('UMI inventory',molecular_feature=UMI,length_bp=8),role('capture-well barcode inventory',molecular_feature=CAPTURE_WELL,length_bp=10)],label='unplaced hash-class features; not an extra freeDNA chain')
   sc.note('hash daughterclass','Physical LNA residues belong to original capture molecules; DNA copying does not reproduce LNA chemistry. Native full primer-end placement is unassigned.')
  sc.strand('PCRwell indexinventory',[role('PCRP5 coordinate',molecular_feature=P5,length_bp=10),role('PCRP7 coordinate',molecular_feature=P7,length_bp=10)],label='unplaced PCRwell coordinates of daughterDNA; sample-specific members unassigned')
  if carried_originals:sc.strand('carried originals',[role('possible freeRNA/originalhash/capture/genomicDNA/primers and non-targetclasses; physical recovery unassigned')],label='independent possible co-carried molecular populations')
  return sc
 if not hash_only:
  sc.strand('genome',[role('native gapped indexed genomicDNA' if tagged else 'native genomic DNA')],label='independent genomic DNA population')
  if tagged:
   sc.strand('N5 inventory',[role('transferredN5 end; nativegap/strand placement unassigned',molecular_feature=N5,length_bp=8)],label='N5 feature inventory, not free genomic hash')
   sc.strand('N7 inventory',[role('transferredN7 end; nativegap/strand placement unassigned',molecular_feature=N7,length_bp=8)],label='N7 feature inventory')
 if hashed and not atac_only:sc.strand('hash',hash_parts(),label='independent samplehash DNA originals')
 if captured and not atac_only:
  sc.strand('capture',extended_capture_parts() if extended else capture_parts(),label='extendedcapture DNA' if extended else 'physical capture primer')
 sc.strand('possible carriedclasses',[role('possible originalRNA/protein/primers/nonproductiveDNA; source-specificphysical recovery unassigned')],label='independent possible co-carried molecules')
 return sc

def oligos():
 yield 'Sample hash:5′-'+HASH_PREFIX+'[10ntsamplehash]B'+'A'*30+'-3′'
 yield 'Published capture:5′-'+CAPTURE_PREFIX+'NNNNNNNN[10ntfirstwellindex]'+CAPTURE_T30_WRITTEN+'VN-3′; + denotes followingLNA-T.'
 for label,seq in [('N5-1 transferred',P5_I5_1_TRANSFERRED),('N7-1 transferred',P7_I7_1_TRANSFERRED),('5Pnontransfer','/5Phos/'+TN5ME_REV),('customR1',CUSTOM_R1),('customR2',CUSTOM_R2),('customI1',CUSTOM_I1),('customI2',CUSTOM_I2)]:yield label+':5′-'+seq+'-3′'

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(key,label,kind=M.CONDITION,state_=None):return g.input(key,label,kind,state=state_,source=SOURCE)
 def op(key,label,kind,x,state_,extra=(),**kw):
  y=g.product(key+'_out',label,M.MOLECULAR,state=state_);g.react(key,label,kind,((x,I.TEMPLATE),*extra),(y,),**kw);return y
 def unresolved(x,why):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))
 def recover(key,label,x):
  selection=inp(key+'_selection',label,M.SELECTION);keep=g.product(key+'_out','retained '+x.label,M.MOLECULAR,state=x.state);waste=g.product(key+'_waste','removed physical wash/flowthrough fraction',M.WASTE)
  g.react(key,label,K.CLEANUP,((x,I.TEMPLATE),(selection,I.SELECTION)),(keep,waste),changes_molecule=False);g.discard(waste,'Physical non-retained fraction; species-complete depletion not inferred.');return keep
 nuclei=g.input('nuclei','permeabilized nuclei separated bysample;selected two-level route',M.BIOLOGICAL,state=state(),primary=True)
 hash_=inp('hash_oligo','source ssDNA samplehash;source0.5pmol/1000cells',M.OLIGO,oligo_state('sourcehash',hash_parts()))
 x=op('hash','Absorb hash DNA into nuclei;ice5min',K.BINDING,nuclei,state(hashed=True),((hash_,I.STRUCTURAL),))
 fix=inp('fixative','1%finalformaldehyde15minice')
 x=op('fix','Fix hash-labelled nuclei',K.CROSS_LINKING,x,x.state,((fix,I.CONDITION),))
 peers=inp('sample_peers','independently hashed/fixed other sample populations',M.MOLECULAR,state(hashed=True))
 x=op('pool_samples','Pool independently fixed sample nuclei',K.POOL,x,x.state,((peers,I.TEMPLATE),),changes_molecule=False)
 x=recover('fix_wash','500gpellet/removefixative;resuspend/tweenwash/repellet',x)
 freeze=inp('freeze','sourcefreezingbuffer/flashfreeze−80C')
 x=op('freeze_thaw','Freeze then thaw poolednuclei',K.THERMAL_TREATMENT,x,x.state,((freeze,I.CONDITION),))
 allocation=inp('firstwell_rule','source5000nuclei/well;independent96wellallocations')
 first=g.product('firstwell_out','selectedfirst-roundwellnuclei',M.MOLECULAR,state=x.state)
 remainder=g.product('unallocated_nuclei','poolednuclei outside selectedallocation',M.MOLECULAR,state=x.state)
 g.react('firstwell','Allocate5000nuclei toselectedfirstwell',K.SAMPLING,((x,I.TEMPLATE),(allocation,I.CONDITION)),(first,remainder),changes_molecule=False)
 unresolved(remainder,'Unallocatedpoolmaterial outside selectedfirstwell lineage; physicaldispositionunassigned.')
 x=first
 capture=inp('capture_oligo','publishedLNAcapture/UMI8/firstwell10',M.OLIGO,oligo_state('captureprimer',capture_parts()))
 anneal=inp('anneal_conditions','55C5min thenice5min')
 x=op('anneal','Anneal the capture primer to sample-hash DNA',K.HYBRIDIZATION,x,state(hashed=True,captured=True),((capture,I.STRUCTURAL),(anneal,I.CONDITION)))
 pol=inp('capture_pol','NEBNextHighFidelity2X;55C10min',M.CATALYST)
 x=op('extend_hash','INFERRED — extend the capture strand through the hash ID and handle',K.EXTENSION,x,state(hashed=True,captured=True,extended=True),((pol,I.CATALYST),))
 stock=inp('loaded_tn5_stock','Selected mixed N5/N7 transposome reagent',M.MOLECULAR)
 adapters=g.product('indexed_tn5_adapters','Indexed N5/N7 loading contribution of that reagent',
                    M.ADAPTER,state=loading_scene())
 tn5=g.product('tn5','Catalytic contribution of the same reagent',M.CATALYST)
 g.react('loaded_tn5_roles','Identify adapter and catalytic contributions from the indexed transposomes',
         K.GENERIC,((stock,I.TEMPLATE),),(adapters,tn5),changes_molecule=False)
 tag_buffer=inp('tag_buffer','Tagmentation buffer and CLB. 55 °C for 15 min.',M.CONDITION)
 g.declare_reviewed_scope((stock.id,'loaded_tn5_roles',tag_buffer.id),SOURCE)
 tagged=g.product('tagged','tagmentedgenome plus independent capturedhashes',M.MOLECULAR,state=state(hashed=True,captured=True,extended=True,tagged=True));other=g.product('tag_other','other/unconverted genomicDNA',M.MOLECULAR,state=x.state)
 g.react('tagment','Add first-round indexes to genomic fragments by tagmentation',K.TAGMENTATION,((x,I.TEMPLATE),(adapters,I.STRUCTURAL),(tn5,I.CATALYST),(tag_buffer,I.CONDITION)),(tagged,other))
 stop=inp('stop_mix','EDTA/spermidine;37C15min')
 x=op('stop','Stop transposition in the entire first-well reaction',K.QUENCHING,
      tagged,tagged.state,((other,I.TEMPLATE),(stop,I.CONDITION)))
 peer_view = Scene()
 peer_view.strand('other indexed fragments', [role('Distinct N5 and N7 combinations; members unassigned')],
                  label='Genomic DNA from other first-round wells')
 peer_view.strand('other hash-derived molecules', [role('Independent first-well-tagged hash products')],
                  label='Separate sample-hash and capture-product populations')
 otherwells=inp('firstwell_peers','independently indexed/captured first-roundwell populations',
                M.MOLECULAR,peer_view)
 pool_view = state(hashed=True,captured=True,extended=True,tagged=True)
 pool_view.strand('additional wells', [role('Independently indexed genomic and hash molecules')],
                  label='Contributions from other first-round wells')
 x=op('pool_firstwell','Pool the first-round wells',K.POOL,x,pool_view,
      ((otherwells,I.TEMPLATE),),changes_molecule=False)
 dapi=inp('sort_dapi','DAPI dye for fluorescence-based sorting',M.MOLECULAR)
 x=op('stain_for_sort','Add DAPI to the pooled nuclei before sorting',K.BINDING,x,x.state,
      ((dapi,I.STRUCTURAL),))
 sort=inp('sort_rule','DAPI FACS; limited nuclei per second-round well')
 well_buffer=inp('second_well_buffer','Preloaded EB and SDS in the second-round plate. Reverse crosslinking at 65 °C.')
 proteinase=inp('proteinase','Proteinase K in the preloaded reverse-crosslinking buffer',M.CATALYST)
 selected=g.product('sorted','Nuclei allocated to the preloaded second-round well',M.MOLECULAR,state=x.state)
 unused=g.product('unsorted','Nuclei outside the selected second-round well',M.MOLECULAR,state=x.state)
 g.react('sort','Redistribute nuclei into second-round wells',
         K.PARTITION,((x,I.TEMPLATE),(sort,I.CONDITION),(well_buffer,I.CONDITION),
                      (proteinase,I.CATALYST)),(selected,unused),changes_molecule=False)
 unresolved(unused,'Outside the selected well; collection and disposal remain unassigned.')
 x=op('reverse_crosslinks','Reverse crosslinks in the sorted nuclei',
      K.DEPROTEINIZATION,selected,selected.state,((proteinase,I.CATALYST),(well_buffer,I.CONDITION)))
 f = inp('pcr_p5', 'Indexed P5 primer for this well', M.OLIGO)
 hash_copy = hash_capture_copy_reference()
 r = inp('pcr_p7', 'Indexed P7 primer for this well; S7 arm shown', M.OLIGO,
         hash_copy.primer)
 pcrmix = inp('pcr_mix', 'NEBNext High-Fidelity 2× PCR Master Mix', M.MOLECULAR)
 initial_enzyme = g.product('pcr_initial_enzyme', 'Polymerase from the supplied PCR Master Mix', M.CATALYST)
 initial_components = g.product('pcr_initial_components', 'Other components of the same Master Mix', M.MOLECULAR)
 g.react('pcr_mix_inventory', 'Identify co-present PCR Master Mix contributions', K.GENERIC,
         ((pcrmix, I.TEMPLATE),), (initial_enzyme, initial_components),
         changes_molecule=False, source=SOURCE)
 water = inp('pcr_water', 'Water added to the PCR mix', M.MOLECULAR)
 bsa = inp('pcr_bsa', 'BSA added to the PCR mix', M.MOLECULAR)
 initial = inp('initial_hold', '72 °C for 5 minutes before cycling')
 initial_input = x
 x = g.product('initial_extension_out', 'Post-extension preparation in the same PCR well',
               M.MOLECULAR, state=initial_input.state)
 f_in_well = g.product('p5_in_well', 'Indexed P5 primer available in the well', M.OLIGO)
 r_in_well = g.product('p7_in_well', 'Indexed P7 primer available in the well; S7 arm shown',
                       M.OLIGO, state=r.state)
 enzyme = g.product('pcr_enzyme', 'Polymerase from the supplied PCR Master Mix', M.CATALYST)
 other_components = g.product('pcr_components', 'Other PCR mix components in the well', M.MOLECULAR)
 g.react('initial_extension', 'Prepare the templates for index PCR', K.EXTENSION,
         ((initial_input, I.TEMPLATE), (f, I.STRUCTURAL), (r, I.STRUCTURAL),
          (initial_enzyme, I.CATALYST), (initial_components, I.STRUCTURAL),
          (water, I.STRUCTURAL), (bsa, I.STRUCTURAL),
          (initial, I.CONDITION)), (x, f_in_well, r_in_well, enzyme, other_components),
         source=SOURCE)
 g.declare_reviewed_scope((water.id, bsa.id, "pcr_mix_inventory"), SOURCE)
 copy_view = oligo_state('Conditional ordinary DNA copy, terminal window only',
                         [replace(part, inferred=True) for part in hash_copy.product()])
 g.annotate(DetailView(initial_input.id, 'INFERRED — S7-initiated copy of the hash-capture terminal window',
                       hash_copy.statement, state=hash_copy.rows()))
 g.annotate(DetailView(x.id, 'INFERRED — conditional daughter of the initial hash copy',
                       'This copied DNA strand is shown independently from the primed template. '
                       'Full copying and native product populations remain unresolved.',
                       state=copy_view))
 # Step 7 of the linked two-level protocol names the shared Nextera handle classes.
 # The exact indexed oligos and the capture or gap-fill intermediates remain open.
 hash_contacts = nextera_handle_contacts(
     Construct([replace(part, inferred=True, note='') for part in extended_capture_parts()],
               name='Conditional ordinary DNA duplex copied from a full hash extension'),
     'The printed capture and hash oligos supply the two local handles after copying. '
     'The physical LNA capture strand and the unresolved VN junction remain outside this duplex contact check.')
 atac_contacts = nextera_handle_contacts(
     Construct([
         Segment('Transferred N5 terminal window', P5_I5_1_TRANSFERRED[:len(nx.S5)], inferred=True),
         role('Remaining tagged genomic fragment and adapter intervals', inferred=True),
         Segment('Copied N7 terminal window', revcomp(P7_I7_1_TRANSFERRED[:len(nx.S7)]), inferred=True),
     ], name='Conditional opposite-end ATAC duplex'),
     'Table 4 supplies the terminal windows of the N5 and N7 transferred oligos. '
     'The checked contacts require a copied duplex carrying both windows. The native gap '
     'and exact gap-filling products remain unresolved.')
 g.annotate(DetailView(x.id, 'INFERRED — Nextera arm contacts on a copied hash',
                       hash_contacts.statement, state=hash_contacts.rows()))
 g.annotate(DetailView(x.id, 'INFERRED — Nextera arm contacts on a copied ATAC fragment',
                       atac_contacts.statement, state=atac_contacts.rows()))
 product = g.product('amplified', 'Co-amplified ATAC and hash daughter classes', M.MOLECULAR,
                     state=state(copied=True, carried_originals=False))
 original = g.product('pcr_originals', 'Original capture, hash and genomic DNA classes',
                      M.MOLECULAR, state=x.state)
 pcr_program = inp('pcr_program', '22 amplification cycles followed by final extension')
 g.react('pcr', 'Add second-round indexes to both library classes by PCR', K.PCR,
         ((x, I.TEMPLATE), (f_in_well, I.STRUCTURAL), (r_in_well, I.STRUCTURAL),
          (enzyme, I.CATALYST), (other_components, I.STRUCTURAL), (pcr_program, I.CONDITION)),
         (product, original), geometry=StrandPCRGeometry(
             x.state, (PCRStrandContact('capture', r_in_well.id, hash_copy.primer, len(nx.S7)),),
             'The linked two-level protocol names the shared Nextera handle classes. The '
             'localized S7 footprint is supported on the representative carried capture strand. '
             'Full indexed primer orders, LNA traversal and native genomic gap filling remain open.'))
 pooled_state = state(copied=True)
 peer_pcr = Scene()
 peer_pcr.strand('other wells', [role('Independent ATAC and hash libraries; barcode combinations unassigned')],
                 label='Products from other second-round wells')
 pcrpeers = inp('pcrwell_peers', 'Post-PCR mixtures from the other wells', M.MOLECULAR, peer_pcr)
 x = op('pool_pcr', 'Pool the indexed libraries from the PCR wells', K.POOL, product, pooled_state,
        ((original, I.TEMPLATE), (pcrpeers, I.TEMPLATE)), changes_molecule=False)
 column=inp('column_bind_selection','DNA Clean & Concentrator column and DNA binding buffer',M.SELECTION)
 bound=g.product('column_bind_out','Pooled DNA retained on the concentration column',
                 M.MOLECULAR,state=x.state)
 flowthrough=g.product('column_bind_waste','Unretained column fraction',M.WASTE)
 g.react('column_bind','Bind the pooled libraries to the concentration column',
         K.CLEANUP,((x,I.TEMPLATE),(column,I.SELECTION)),(bound,flowthrough),
         changes_molecule=False)
 g.discard(flowthrough,'Excluded from the retained column fraction.')
 eb=inp('column_selection','100 µL EB elution buffer')
 concentrated=g.product('column_out','Concentrated library pool in 100 µL EB',
                        M.MOLECULAR,state=bound.state)
 column_residue=g.product('column_waste','Used column and uneluted residual material',M.WASTE)
 g.react('column','Recover concentrated libraries from the column',
         K.CLEANUP,((bound,I.TEMPLATE),(eb,I.CONDITION)),(concentrated,column_residue),
         changes_molecule=False)
 g.discard(column_residue,'Outside the recovered eluate; species-specific retention remains open.')
 x=concentrated
 gel_condition=inp('gel_run_conditions','Published 1% agarose gel')
 x=op('gel_run','Resolve the concentrated pool by agarose gel electrophoresis',
      K.GENERIC,x,x.state,((gel_condition,I.CONDITION),),changes_molecule=False)
 gel=inp('gel_selection','Published hash 199 bp and ATAC approximately 200–3000 bp cut intervals',M.SELECTION)
 atac_slice=g.product('atac_gel_slice','Excised genomic ATAC gel interval',M.MOLECULAR,
                      state=state(tagged=True,copied=True,atac_only=True))
 hash_slice=g.product('hash_gel_slice','Excised sample-hash gel band',M.MOLECULAR,
                      state=state(hashed=True,captured=True,extended=True,copied=True,hash_only=True))
 rest=g.product('gel_rest','Gel regions outside source cut windows',M.WASTE)
 g.react('gel','Excise the two library fractions from the gel',K.SELECTION,
         ((x,I.TEMPLATE),(gel,I.SELECTION)),(atac_slice,hash_slice,rest))
 g.discard(rest,'Unselected gel regions. Co-eluting molecules within the selected slices remain unassigned.')

 def extract_slice(name, slice_, eluate):
  library_name = 'ATAC' if name == 'atac' else 'sample-hash'
  stock=inp(name+'_gel_extraction_kit','Nucleospin PCR and Gel Extraction workup for '+name,M.SELECTION)
  library=g.product(name+'_library',name+' DNA library recovered in '+eluate+' µL eluate',
                    M.LIBRARY,state=slice_.state)
  reject=g.product(name+'_gel_extraction_reject','Separated gel-extraction rejects',M.WASTE)
  g.react(name+'_gel_extraction','Recover the '+library_name+' library from its gel slice',
          K.CLEANUP,((slice_,I.TEMPLATE),(stock,I.SELECTION)),(library,reject))
  g.discard(reject,'Physical extraction reject from this slice.')
  return library

 quant_source = 'Linked two-level author protocol, protocols.io ID 87966, step 8'
 qubit = g.input('gel_eluate_qubit', 'Qubit dsDNA BR assay',
                 M.CONDITION, source=quant_source, inferred=True)

 def quantify_library(name, library):
  aliquot = g.product(name+'_qc_aliquot', name+' concentration assay sample', M.QC,
                      state=library.state, inferred=True)
  retained = g.product(name+'_sequencing_pool', name+' library retained for a separate run',
                       M.LIBRARY, state=library.state)
  g.react(name+'_qc_split', 'INFERRED — allocate a '+name+' concentration assay sample',
          K.SPLIT, ((library,I.TEMPLATE),), (retained,aliquot), source=quant_source)
  measured = g.product(name+'_qc_measured', name+' concentration measured', M.QC, inferred=True)
  g.react(name+'_quantitation', 'INFERRED — quantify the '+name+' gel eluate by Qubit',
          K.GENERIC, ((aliquot,I.TEMPLATE),(qubit,I.CONDITION)), (measured,),
          source=quant_source, changes_molecule=False)
  g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical sample.'))
  g.declare_reviewed_scope((name+'_qc_split',name+'_quantitation',retained.id),quant_source)
  return retained

 atac=quantify_library('atac',extract_slice('atac',atac_slice,'50'))
 hashes=quantify_library('hash',extract_slice('hash',hash_slice,'25'))
 g.declare_reviewed_scope(('gel_eluate_qubit',),quant_source)
 g.sequence(atac,SequencingPlan(acquired_roles=sp.ROLES,read_lengths={'Read 1':51,'Read 2':51,'Index 1 (i7)':18,'Index 2 (i5)':18},read_uses={'Read 1':'include','Read 2':'include','Index 1 (i7)':'extract','Index 2 (i5)':'extract'},limitation='Sourcecustomsequencingprimerinventory shownabove. I1=8+27dark+10 andI2=10+21dark+8;18acquiredbases each. Complete nativeprimerlanding/endstructureunassigned; no samplehash isagenomicinsertsegment.'))
 g.sequence(hashes,SequencingPlan(acquired_roles=sp.ROLES,read_lengths={'Read 1':18,'Index 1 (i7)':10,'Index 2 (i5)':10},read_uses={'Read 1':'extract','Read 2':'extract','Index 1 (i7)':'extract','Index 2 (i5)':'extract'},limitation='SourcehashRead2≥16,Read1=18,index1/index2=10. PublishedUMI/P5-versuscapture-well assignmentconflictswithorderedcapturegeometry; cycles arenotassignedtobarcodeuntilresolved. Complete nativeprimerlandingunassigned.'))
 g.declare_reviewed_scope((*REVIEWED, pcr_program.id),SOURCE);return g.require_publishable()
REVIEWED=('nuclei','hash_oligo','hash','fixative','fix','sample_peers','pool_samples','fix_wash_selection','fix_wash','freeze','freeze_thaw','firstwell_rule','firstwell','capture_oligo','anneal_conditions','anneal','capture_pol','extend_hash','indexed_tn5_adapters','tn5','tagment','stop_mix','stop','firstwell_peers','pool_firstwell','sort_dapi','stain_for_sort','sort_rule','second_well_buffer','sort','proteinase','reverse_crosslinks','pcr_p5','pcr_p7','pcr_mix','initial_hold','initial_extension','pcr','pcrwell_peers','pool_pcr','column_bind_selection','column_bind','column_selection','column','gel_run_conditions','gel_run','gel_selection','gel','atac_gel_extraction_kit','atac_gel_extraction','hash_gel_extraction_kit','hash_gel_extraction','atac_library','hash_library')
