"""Protocol-owned 6mACE-seq model and finished schematic page."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, Scene, Segment, complement_segments,
                      feature, oligo, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from endprep import blunt_duplex_scene
from protocol_graph import DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, SequencingPlan, SourceItem, SourceCoverage, AnnotationSlot
from protocol_views import render_annotations
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import P5, P7, TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SMALL_RNA_RA5
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, *, kind=K.MOLECULAR, condition=None):
    reagent = g.input(ident + '_condition', condition or source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', kind, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    from protocol_views import SequencingReadout, SourceRead, assemble_page
    g = protocol_graph()
    route = workflow_from_protocol_graph(
        g, 'library', stop_steps={'recovered_step'},
        omit_unchanged={'forward_cleanup_step'},
    )
    return assemble_page(g, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>6mACE-seq photo-crosslinks an anti-6mA antibody to genomic DNA, ligates a reverse '
        'adapter, and digests unprotected DNA with lambda and RecJf exonucleases. The released '
        'protected strand is primed with PG162, copied with Phi29, given a forward adapter and '
        'amplified. A single-end read starts at the protected end, so the first mapped base marks '
        'a candidate 6mA site. <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1093/nar/gky1104">Koh et al., Nucleic Acids Research (2018)</a>'
        ' · <a href="' + NOTES + '">Research notes and source evidence</a></p>',
        info(CAVEAT + ' The TruSeq PCR primers are the standard Illumina TruSeq Small RNA RP1/RPI '
             'family the Methods name, drawn as inferred; the study index, loaded primer stock and '
             'instrument read mask are not reported.'),
        '<h2>From the eluted protected DNA to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full protection, digestion and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'sequenced_library')), '</details>',
        '<details><summary>Reference oligo orders</summary>', info(SOURCE), *oligos(), '</details>',
        '<details><summary>Polymerase reference and PCR contacts</summary>',
        info(f'<a href="{PHI29_REFERENCE}">{PHI29_AUTHORITY}</a>. '
             'The current product reference supports the displacement capability used in the local model.'),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            'sequenced_library',
            caption='INFERRED — candidate HEK293T library duplex (RP1/RPI reference ends)',
            note=('Single-end Read 1 reports the strand of an exonuclease-protected DNA fragment. '
                  'After 3′ adapter trimming and alignment, the first mapped nucleotide gives a '
                  'candidate 6mA coordinate. The published assay calibrated this interpretation '
                  'with a single-site control; the HEK293T analysis required support across all '
                  'three replicates. The first instrument cycle and exact sequencing-primer '
                  'landing remain open.'),
            reads=(SourceRead('Read 1', 'variable (deposited mean about 74)',
                              'Protected human DNA fragment from its protected end; the 3′ '
                              'adapter is trimmed and the first mapped base gives the site',
                              'include'),)),
        '</main>',
    ])

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    predecessor = g.materials['extended'].state
    product = g.materials['forward_ligation_product'].state
    c('The forward-ligation view retains the original protected strand and the PG163 partner',
      (product.strands['retained protected strand'].segs,
       product.strands['paired PG163'].segs[0].top,
       product.strands['paired PG163'].partner),
      (predecessor.strands['recovered'].segs, SOURCE_OLIGOS['PG163'][0],
       'PG164 in adapter-bearing class'))
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    from source_oligo_check import candidates
    c('Known PG polymers reach the actual source transcription guard',{x.material for x in candidates(g)},{'reverse_adapter','pg162','forward_ligation_adapter'})
    c('Reviewed end and TruSeq geometry hold is recorded as excluded', g.source_coverage['pending_assembly'].disposition, 'excluded')
    c('Conditional indexed daughter adds the RPI index region to the RP1-founded molecule',
      [(part.feature.id, len(part)) for part in g.materials['library'].state.strands['top'].segs
       if part.feature], [('mace.reference_index', 6)])
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Every physical DNA output has a declared downstream operation or terminal', not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    for step_id in ('lambda','recj'):
        c(step_id+' digestion does not physically discard products',all(g.materials[mid].kind is not K.WASTE for mid in g.steps[step_id].outputs))
    from checks import Source,have
    from storage import sources_root
    src=Source(sources_root()/HERE.parent.name/'nar_gky1104_supp_gky1104_supplemental_files_Table_S1.xlsx.txt','Published gky1104 TableS1, standard get_sources bundle')
    if have(c,src,label='published adapter transcription'):
        table=src.path.read_text()
        for name,(seq,mod5,mod3) in SOURCE_OLIGOS.items():
            c(name+' exact published table row including terminal phosphate', any([col.strip() for col in line.split('\t')[:2]]==[name,('/5Phos/' if mod5 else '')+seq] for line in (v.strip() for v in table.splitlines())))
    c.report()

PAGE_FILE='6mace-seq.html'
TITLE='6mACE-seq (DNA)'
NOTES='01_6mace-seq.html'
SOURCE='<a href="https://doi.org/10.1093/nar/gky1104">Defining article</a>; Published main Methods82–84; published TableS1 rows3–7; Supplementary Methods/legends relevant headings and FigS1–S2'
PHI29_AUTHORITY = "NEB M0269 Product Information, strand-displacing DNA synthesis"
PHI29_REFERENCE = "https://www.neb.com/en/products/m0269-phi29-dna-polymerase"
CAVEAT=('Human DNA protection branch. The post-release PG162 contact uses the PG160 order. '
        'The inferred forward seal and RP1 copy require sufficient end repair and a ligation-ready '
        'PG164 donor. The protected-strand identity, actual forward seal and sequencing primers '
        'remain open. Protection and digestion can leave other DNA classes. Lambda and RecJf '
        'are separate reactions with washes.')

ASSEMBLY_REVIEW = (
    'Reviewed 2026-12-20: the published PMC6294517 Methods (6mACE-seq library preparation and '
    'data analysis, JATS lines 82–88; PDF text lines 142–215), published Table S1 (all rows) and '
    'the published Supplementary Methods and legends (DIP-qPCR, Fig. S1–S2, Table S1/S2 '
    'identities). The library Methods cite no other protocol, kit manual or predecessor for the '
    'adapters, extension, ligation or PCR, so no delegated procedural original applies. The '
    'sources name only "Truseq PCR primers" and Phusion master mix; under the 2026-12-20 '
    'standard-chemistry rule the TruSeq Small RNA RP1/RPI family is drawn as an inferred '
    'reference (PG163 equals RA5, PG162 equals RTP). PG164 carries no written 5′ modification '
    'in Table S1, so the forward seal stays conditional; the reciprocal seal, the study index, '
    'the loaded primer stock and the instrument read mask are unassigned study values and are '
    'shown as explicit limits on the page rather than as missing source documents.')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    current=g.input('dna','source human genomic DNA/chromatin; genomic bases unassigned',K.MOLECULAR,state=molecule('source DNA',(role('genomic DNA; coordinates and sequence unassigned'),)),primary=True)
    shear_source = "Wang et al., published 6mACE-seq library preparation, PMC6294517 JATS line 84"
    acoustic = g.input('shear_reagent', 'Covaris physical fragmentation', K.CONDITION,
                       source=shear_source)
    fragments = g.product('shear_product', 'Fragmented human genomic DNA and co-present RNA',
                          K.MOLECULAR, state=molecule('fragment mixture', (
                              role('fragmented genomic DNA; molecular ends unassigned'),
                              role('co-present RNA'))))
    g.react('shear', 'Fragment genomic DNA by acoustic shearing', S.FRAGMENTATION,
            ((current, R.TEMPLATE), (acoustic, R.CONDITION)), (fragments,), source=shear_source)
    rnase = g.input('shear_rnase', 'Source RNase A/T1 stock', K.CATALYST, source=shear_source)
    depleted = g.product('shear_rnase_product', 'Fragment mixture after RNA digestion',
                         K.MOLECULAR, state=molecule('RNA digestion mixture', (
                             role('fragmented genomic DNA; same DNA template'),
                             role('RNA-derived material; extent unquantified'))))
    g.react('shear_digest_rna', 'Digest co-present RNA without assigning DNA end chemistry',
            S.DIGESTION, ((fragments, R.TEMPLATE), (rnase, R.CATALYST)), (depleted,),
            source=shear_source)
    current = cleanup(g, 'shear_cleanup', 'Recover genomic DNA fragments with AMPure XP',
                      depleted, molecule('retained genomic DNA', (
                          role('fragmented human genomic DNA; ends and RNA carryover unresolved'),)))
    g.declare_reviewed_scope(('shear_rnase', 'shear_digest_rna', 'shear_cleanup_condition',
                              'shear_cleanup_step'), shear_source)
    reagent=g.input('crosslink_reagent','Actual anti6mA antibody supply; overnight4C then254nmUV6x0.15J/cm2 source programme, no assumed complete binding/crosslinking',K.MOLECULAR)
    product=g.product('crosslink_product','Anti6mA incubation then254nmUV6x0.15J/cm2',K.MOLECULAR,state=molecule('source product classes',(role('genomic DNA population with UV antibody adducts at selected sites and uncrosslinked background'),)))
    crosslink_program=g.input('crosslink_program','Source antibody incubation overnight4C, split50ul UV aliquots and254nm6x0.15J/cm2',K.CONDITION)
    g.react('crosslink','Photo-crosslink anti-6mA antibody to bound genomic DNA',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(crosslink_program,R.CONDITION)),(product,))
    current=product
    reagent=g.input('capture_reagent','BSA-blocked Protein A Dynabeads',K.SELECTION)
    product=g.product('capture_product','DNA–antibody complexes associated with Protein A beads',K.MOLECULAR,state=molecule('source product classes',(role('bead-associated DNA-antibody complexes and possible nonspecific DNA'),)))
    other=g.product('capture_other','Separated capture flow-through; partition unquantified',K.WASTE)
    g.react('capture','Capture DNA–antibody complexes on Protein A beads',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(reagent,R.SELECTION)),(product,other))
    g.discard(other,'Flow-through outside the bead-associated preparation.')
    current = cleanup(g, 'capture_wash',
                      'Wash captured DNA sequentially with buffers 1–3, TE and Tris',
                      product, product.state)
    g.declare_reviewed_scope(('capture_wash_condition', 'capture_wash_step'),
                             'Published 6mACE-seq library Methods, PMC6294517 line 84')
    reagent=g.input('endrepair_reagent','T4DNA polymerase12C30min then source bead washes',K.CATALYST)
    core = Construct([Segment('Genomic duplex', 'N' * 12, placeholder=True,
                              note='Schematic width')], name='Representative captured genomic DNA')
    product = g.product('endrepair_product', 'On-bead end-repaired captured DNA',
                        K.MOLECULAR, state=blunt_duplex_scene(
                            core, label='Selected blunt end class; pre-PNK terminal groups unassigned'))
    g.react('endrepair','Blunt the captured DNA ends with T4 DNA polymerase',S.END_REPAIR,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'endrepair_wash','Actual source sequential bead washes after endrepair',current,current.state)
    reagent=g.input('pnk_reagent','T4PNK37C30min then source bead washes',K.CATALYST)
    reverse_substrate = blunt_duplex_scene(
        core, label='Selected blunt duplex with phosphorylated ligating end',
        five_prime_phosphates=(True, None))
    reverse_substrate.ligation_end('top', 'Genomic duplex', kind='blunt',
                                  polarity='5-prime', owner='substrate')
    product=g.product('pnk_product','T4PNK37C30min then source bead washes',K.MOLECULAR,state=reverse_substrate)
    g.react('pnk','Phosphorylate captured DNA 5′ ends with T4 PNK',S.PHOSPHORYLATION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'pnk_wash','Actual source sequential bead washes after pnk',current,current.state)
    reverse_adapter = adapter_duplex("PG160", "PG161")
    reverse_adapter.ligation_end('PG161', 'paired interval', kind='blunt',
                                polarity='3-prime', owner='adapter')
    reverse_geometry = AdapterLigationGeometry.known(
        'blunt', reverse_substrate, reverse_adapter,
        statement='Published Methods and Table S1 support a selected 3′ PG161 end facing '
                  'a phosphorylated genomic 5′ end. The distal PG161 overhang remains visible.')
    genomic = reverse_substrate.strands['top'].segs[0]
    current = source_ligation(
        g, 'reverse', 'INFERRED — ligate the PG160/PG161 reverse adapter',
        current, reverse_adapter, geometry=reverse_geometry, state=reverse_product_view(genomic),
    )
    current = cleanup(g, 'reverse_wash', 'Actual source sequential bead washes after reverse',
                      current, current.state)
    reagent = g.input('fill_reagent', 'On-bead Phi29 DNA polymerase (NEB M0269)',
                      K.CATALYST, source=PHI29_AUTHORITY)
    product = g.product('fill_product', 'Selected on-bead reverse-adapter fill product',
                        K.MOLECULAR, state=reverse_product_view(genomic, filled=True), inferred=True)
    g.react('fill', 'INFERRED — fill across PG161 from the opposing genomic 3′ end', S.EXTENSION,
            ((current, R.TEMPLATE), (reagent, R.CATALYST)), (product,),
            reason='The selected fill is conditional on the shown nick and continued template contact. '
                   'The discarded/wash fractions are represented at the separate workup.',
            source=PHI29_AUTHORITY)
    current=product
    current=cleanup(g,'fill_wash','Actual source sequential bead washes after fill',current,current.state)
    reagent=g.input('pnk2_reagent','Second T4PNK then source bead washes',K.CATALYST)
    phosphorylated = deepcopy(current.state)
    phosphorylated.note('PG161-genome', 'The original PG161 distal phosphate stays on this selected strand. '
                        'The second kinase treatment targets available 5′ ends; the other genomic '
                        'terminus and the fraction phosphorylated remain unassigned.')
    product=g.product('pnk2_product','Second T4PNK then source bead washes',K.MOLECULAR,
                      state=phosphorylated,inferred=True)
    g.react('pnk2','Phosphorylate available 5′ ends again with T4 PNK',S.PHOSPHORYLATION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'pnk2_wash','Actual source sequential bead washes after pnk2',current,current.state)
    reagent=g.input('lambda_reagent','Lambda37C30min',K.CATALYST)
    product=g.product('lambda_product','Lambda37C30min',K.MOLECULAR,state=mixture(('protected DNA',(role('antibody-protected DNA class; no perfect protection asserted'),)),('Lambda digestion debris',(role('degraded DNA and other reaction fragments retained until source washes'),))))
    g.react('lambda','Digest unprotected 5′-phosphorylated strands with lambda exonuclease',S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'lambda_wash_product','Actual source bead washes after Lambda',current,molecule('recovered DNA',(role('washed protected DNA; retained/carryover debris unquantified'),)))
    reagent=g.input('recj_reagent','RecJf37C30min',K.CATALYST)
    product=g.product('recj_product','RecJf37C30min',K.MOLECULAR,state=mixture(('protected DNA',(role('protected DNA fraction; exact ends unassembled'),)),('RecJf digestion debris',(role('degraded DNA and other reaction products retained until source washes'),))))
    g.react('recj','Digest unprotected single strands with RecJf',S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST)),(product,))
    current=product
    current=cleanup(g,'recj_wash_product','Actual source bead washes after RecJf',current,molecule('recovered DNA',(role('washed protected DNA fraction; no perfect depletion assumed'),)))
    buffer = g.input('release_reagent', 'Source SDS elution buffer', K.CONDITION)
    eluate = g.product('eluate', 'Released DNA with associated protein before proteinase K',
                       K.MOLECULAR)
    bead_residue = g.product('release_beads', 'Residual bead fraction', K.WASTE)
    g.react('release', 'Elute DNA from the beads', S.EXTRACTION,
            ((current, R.TEMPLATE), (buffer, R.CONDITION)), (eluate, bead_residue))
    g.discard(bead_residue, 'The eluate continues to proteinase K treatment.')
    proteinase = g.input('proteinase_k', 'Source proteinase K', K.CATALYST)
    digested = g.product('proteinase_product', 'Proteinase-treated eluate', K.MOLECULAR)
    g.react('proteinase', 'Treat the eluate with proteinase K', S.DEPROTEINIZATION,
            ((eluate, R.TEMPLATE), (proteinase, R.CATALYST)), (digested,))
    pg160 = Segment('PG160-known reverse adapter region', SOURCE_OLIGOS['PG160'][0],
                    inferred=True)
    genomic_region = Segment('Protected genomic DNA (symbolic length)', 'NNNNNNNN',
                             placeholder=True)
    protected = Construct([
        genomic_region,
        pg160,
        role('Remaining reverse-adapter terminus'),
    ], name='Selected recovered strand with a regional reverse-adapter assignment')
    current = cleanup(
        g, 'recovered', 'Ethanol-precipitate the eluted single-stranded DNA',
        digested, protected,
    )
    primer_construct = Construct([Segment('PG162', SOURCE_OLIGOS['PG162'][0])], name='PG162')
    primer = g.input('pg162', 'PG162 annealed to reverse adapter', K.OLIGO,
                     state=primer_construct)
    phi = g.input('phi29', 'Source post-release Phi29 polymerase', K.CATALYST)
    extension = PrimerExtension(
        protected, primer_construct, len(pg160),
        'PG162 pairs across the PG160-derived sequence. Additional pairing and exact '
        'protected DNA end geometry remain unresolved.',
    )
    copied = extension.product('Selected Phi29 extension strand')
    primer_bases = primer_construct.top()
    unassigned_arm = Segment('PG162 5′ region with unassigned pairing', primer_bases[:-len(pg160)])
    annealed_arm = Segment('PG162 paired 3′ arm', primer_bases[-len(pg160):])
    extension_view = Scene()
    extension_view.strand('recovered', list(protected.segments), label=protected.name)
    extension_view.anneal('Phi29 copy', [unassigned_arm, annealed_arm, *copied.segments[1:]],
                          to='recovered', pair=(annealed_arm.name, pg160.name),
                          label=copied.name, mod3='OH', unpaired=(unassigned_arm.name,))
    extension_view.ligation_end('Phi29 copy', copied.segments[-1].name,
                               kind='blunt', polarity='3-prime', owner='substrate',
                               text='Conditional blunt 3′ hydroxyl after complete copying')
    extension_view.note('Phi29 copy', 'This end is blunt if synthesis reaches the represented '
                        'protected strand’s 5′ boundary. Native endpoint occupancy remains open.')
    extension_view.note('recovered', 'The copied strand has a 3′ hydroxyl after synthesis. '
                        'The reciprocal end register and sealing competence are unassigned.')
    extended = g.product('extended', 'Selected PG162/Phi29 extension product',
                         K.MOLECULAR, state=extension_view, chemical_state=copied,
                         inferred=True)
    g.react('extend', 'INFERRED — local PG162 contact during source Phi29 extension',
            S.EXTENSION, ((current, R.TEMPLATE), (primer, R.STRUCTURAL), (phi, R.CATALYST)),
            (extended,), geometry=extension)
    # This comparison assumes the full illustrated fill survives the digestions.
    full_fill = g.materials['fill_product'].state.strands['opposing genome'].segs
    full_adapter_copy = Segment(
        'Full PG161 copy', ''.join(part.top for part in full_fill[1:]), inferred=True,
    )
    full_pg162_arm = Segment('Complementary PG162 arm', primer_bases[1:], inferred=True)
    single_base = Segment('PG162 5′ base beyond copied interval', primer_bases[:1])
    comparison = Scene()
    comparison.strand('complete fill', [full_fill[0], full_adapter_copy],
                      label='Candidate recovered strand if the full fill survives')
    comparison.anneal('PG162', [single_base, full_pg162_arm], to='complete fill',
                      pair=(full_pg162_arm.name, full_adapter_copy.name),
                      label='PG162', unpaired=(single_base.name,))
    g.annotate(DetailView(
        'extend', 'INFERRED — PG162 contact if the full PG161 copy survives',
        'The complete PG161 copy could pair with the last 21 bases of PG162, '
        'leaving its first 5′ base beyond the depicted interval. This comparison '
        'uses the Table S1 orders and the earlier fill-in product; the extent '
        'of survival through the exonuclease treatment remains open.',
        state=comparison,
    ))
    forward_adapter = adapter_duplex("PG163", "PG164")
    forward_adapter.ligation_end('PG164', 'paired interval', kind='blunt',
                                 polarity='5-prime', owner='adapter')
    forward_geometry = AdapterLigationGeometry.known(
        'blunt', extended.state, forward_adapter,
        statement='Full copying of the representative protected strand gives a blunt '
                  'Phi29 daughter 3′ hydroxyl. It can face the blunt PG164 5′ / PG163 3′ '
                  'adapter boundary from Table S1. PG164 activation and the native seals '
                  'remain open.')
    # Show one conditional product with both original substrate strands and the
    # published adapter duplex still present. Only the PG164 seal is assigned.
    after_forward_ligation = Scene()
    adapter_arm = forward_adapter.strands['PG164']
    adapter_partner = forward_adapter.strands['PG163']
    copy_parts = extended.state.strands['Phi29 copy'].segs
    recovered_strand = extended.state.strands['recovered']
    joined_name = 'PG164 in adapter-bearing class'
    after_forward_ligation.strand(
        joined_name, [*copy_parts, *adapter_arm.segs],
        label='INFERRED — candidate PG164 seal on the Phi29 daughter',
    )
    after_forward_ligation.anneal(
        'retained protected strand', recovered_strand.segs, to=joined_name,
        pair=(pg160.name, annealed_arm.name),
        unpaired=(recovered_strand.segs[-1].name,), label='Retained protected-strand interval',
    )
    after_forward_ligation.anneal(
        'paired PG163', adapter_partner.segs, to=joined_name,
        pair=(adapter_partner.segs[0].name, adapter_arm.segs[0].name),
        label='PG163 remains paired with PG164; reciprocal seal unassigned',
    )
    after_forward_ligation.junction(joined_name, copy_parts[-1].name,
                                    adapter_arm.segs[0].name, 'Conditional Phi29 3′–PG164 5′ seal')
    after_forward_ligation.note(joined_name,
                                'This strand requires a sealable Phi29 end and a 5′-phosphorylated '
                                'PG164 donor. The PG164 order does not specify that phosphorylation.')
    ligated = source_ligation(
        g, 'forward_ligation', 'INFERRED — PG163/PG164 adapter end during T4 DNA ligation',
        extended, forward_adapter, geometry=forward_geometry, state=after_forward_ligation,
    )
    purified=cleanup(g,'forward_cleanup','Source1.7xAMPure purification',ligated,ligated.state)
    amplified = source_pcr(g, 'pcr', 'INFERRED — one human library copy during Phusion/TruSeq PCR',
                           purified)
    final_state = deepcopy(amplified.state)
    final_state.note('companions', 'The source removes primer and adapter dimers. '
                                   'Recovery of other molecular classes remains unresolved.')
    current = cleanup(g, 'library', 'Recover the library after bead-based dimer depletion',
                      amplified, final_state, kind=K.LIBRARY,
                      condition='0.8× AMPure XP bead cleanup')
    acquisition_source = ('Published PMC6294517 library Methods line 84; GEO GSM3357736–GSM3357738 '
                          'and matching HEK293T SRA runs SRR7759388–SRR7759390.')
    nextseq = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION, source=acquisition_source)
    loaded = g.product('sequenced_library', 'Recovered HEK293T library supplied to single-end sequencing',
                       K.LIBRARY, state=current.state)
    g.react('load_library', 'Submit the recovered human library to NextSeq 500',
            S.GENERIC, ((current, R.TEMPLATE), (nextseq, R.CONDITION)), (loaded,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((nextseq.id, 'load_library', loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Trim the 3′ adapter, map to the human reference, and record the first mapped nucleotide'},
        limitation='The published Methods specify single-end reads. The first mapped base '
                   'provides the candidate site coordinate in this analysis. GEO lists the HEK293T '
                   'replicates on NextSeq 500 (GSM3357736–GSM3357738) and the Ab151230 '
                   'replicates on MiSeq (GSM3432533–GSM3432535). SRA statistics for the three '
                   'NextSeq replicates (SRR7759388–SRR7759390) records variable deposited reads. '
                   'The three deposited means and standard deviations in bases are 73.06 ± 6.43, '
                   '73.91 ± 4.66 and 74.08 ± 4.26. Replicate 3 '
                   'GSM3357738 links specifically to SRR7759390. Instrument cycles, '
                   'occupied read-primer sites and index geometry remain open. A bounded '
                   'comparison of two HEK293T deposits supports the PG160-compatible '
                   '17-base interval, including repeated copies in some records. It leaves '
                   'the native adapter boundary open.',
    ))
    # Independently reviewed published preparation inventory; literal inputs and
    # operations, never derived by enumerating graph construction or graph nodes.
    g.declare_reviewed_scope(('dna','shear_reagent','shear','crosslink_reagent','crosslink_program','crosslink','capture_reagent','capture','endrepair_reagent','endrepair','endrepair_wash_condition','endrepair_wash_step','pnk_reagent','pnk','pnk_wash_condition','pnk_wash_step','reverse_adapter','reverse_ligase','reverse','reverse_wash_condition','reverse_wash_step','fill_reagent','fill','fill_wash_condition','fill_wash_step','pnk2_reagent','pnk2','pnk2_wash_condition','pnk2_wash_step','lambda_reagent','lambda','lambda_wash_product_condition','lambda_wash_product_step','recj_reagent','recj','recj_wash_product_condition','recj_wash_product_step','release_reagent','release','proteinase_k','proteinase','recovered_condition','recovered_step','pg162','phi29','extend','forward_ligation_adapter','forward_ligation_ligase','forward_ligation','forward_cleanup_condition','forward_cleanup_step','pcr_forward','pcr_reverse','pcr_master_mix','pcr_cycles','pcr_master_mix_roles','pcr','library_condition','library_step','library'),g.authority)
    g.add_source_item(SourceItem(
        'pending_assembly', 'Native adapter seals and amplification geometry',
        'Table S1 supports the PG162/Phi29 contact and the separate PG163/PG164 adapter. '
        'One conditional forward seal retains the depicted donor, partner, and template intervals. '
        'The TruSeq RP1/RPI reference supports a sequence of two conditional contacts. '
        'Native PG164 activation, the reciprocal seal and actual amplification contacts remain open. '
        'Two human deposits corroborate the PG160-compatible read-through interval. '
        'Exact loaded primer stocks, index and instrument mask remain open.'))
    g.cover_source_item(SourceCoverage('pending_assembly', 'excluded', reason=ASSEMBLY_REVIEW))
    return g

# Published TableS1, source strings retain the terminal phosphate.
SOURCE_OLIGOS = {
    'PG160': ('TGGAATTCTCGGGTGCC','',''),
    'PG161': ('CCTTGGCACCCGAGAATTCCA','5′ phosphate',''),
    'PG162': ('GCCTTGGCACCCGAGAATTCCA','',''),
    'PG163': ('GTTCAGAGTTCTACAGTCCGACGATC','',''),
    'PG164': ('GATCGTCGGACTGTAGAACTCTGAACCACCA','',''),
}
def oligos():
    return [oligo(name,[Segment(name,seq)],five=(mod5+' 5′-' if mod5 else '5′-'),three='-3′'+mod3) for name,(seq,mod5,mod3) in SOURCE_OLIGOS.items()]

def downstream_state(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('background DNA, residual templates and reaction components; exact recovery unquantified'),)))

def adapter_duplex(short_name, long_name):
    short, short_5, short_3 = SOURCE_OLIGOS[short_name]
    long, long_5, long_3 = SOURCE_OLIGOS[long_name]
    stem = revcomp(short)
    start = long.index(stem)
    end = start + len(stem)
    parts = []
    if start:
        parts.append(Segment("5′ overhang", long[:start]))
    parts.append(Segment("paired interval", stem))
    if end < len(long):
        parts.append(Segment("3′ overhang", long[end:]))

    adapter = Scene()
    adapter.strand(long_name, parts, label=long_name, mod5=long_5, mod3=long_3)
    adapter.anneal(short_name, [Segment(short_name, short)], to=long_name,
                   pair=(short_name, "paired interval"), label=short_name,
                   mod5=short_5, mod3=short_3)
    return adapter


def reverse_product_view(genomic, *, filled=False):
    """Selected PG161-to-genome seal, before or after a complete local copy."""
    opposite, = complement_segments([genomic])
    pg161 = SOURCE_OLIGOS['PG161'][0]
    pg160 = SOURCE_OLIGOS['PG160'][0]
    overhang_length = len(pg161) - len(pg160)
    overhang = Segment('distal PG161 interval', pg161[:overhang_length], inferred=True)
    stem = Segment('PG161 stem interval', pg161[overhang_length:], inferred=True)
    scene = Scene()
    scene.strand('PG161-genome', [overhang, stem, genomic], mod5='phosphate',
                  label='PG161 covalently joined to the selected genomic strand')
    scene.junction('PG161-genome', stem.name, genomic.name, 'Inferred seal')
    if filled:
        stem_copy, overhang_copy = complement_segments([overhang, stem])
        scene.anneal('opposing genome', [opposite, stem_copy, overhang_copy],
                     to='PG161-genome', pair=(opposite.name, genomic.name),
                     label='Representative copy across the PG161 interval')
        scene.strand('free PG160', [Segment('released PG160', pg160, inferred=True)],
                      label='PG160 displaced in this selected fill path')
    else:
        scene.anneal('opposing genome', [opposite], to='PG161-genome',
                     pair=(opposite.name, genomic.name), mod3='OH',
                     label='Opposing genomic strand with available 3′ hydroxyl')
        scene.anneal('PG160', [Segment('unsealed PG160', pg160, inferred=True)],
                     to='PG161-genome', pair=('unsealed PG160', stem.name), mod5='OH',
                     label='Separate PG160 facing the 3′ hydroxyl at the nick')
    return scene


def source_ligation(g, ident, label, template, adapter, *, geometry, state=None):
    source = 'Published 6mACE-seq Methods, 6mACE-seq library preparation, and Supplementary Table S1'
    donor = g.input(ident + '_adapter', 'Source adapter duplex and source-written end modifications',
                    K.ADAPTER, state=adapter, source=source)
    ligase = g.input(ident + '_ligase', 'NEB M0202 T4 DNA ligase for this reaction',
                     K.CATALYST, source=source)
    out = g.product(ident + '_product', label, K.MOLECULAR,
                    state=state if state is not None else downstream_state(
                        'source adapter-ligated DNA roles; exact junction assembly unreviewed'),
                    inferred=state is not None)
    g.react(ident,label,S.LIGATION,((template,R.TEMPLATE),(donor,R.STRUCTURAL),(ligase,R.CATALYST)),(out,),geometry=geometry,source=source)
    return out

def source_pcr(g,ident,label,template):
    pg163 = SOURCE_OLIGOS['PG163'][0]
    if pg163 != TRUSEQ_SMALL_RNA_RA5:
        raise ValueError('The RP1 comparator requires the published PG163/RA5 identity')
    rp1 = Construct([Segment('Reference RP1 P5 tail', P5, inferred=True),
                     Segment('Reference RP1 3′ arm', pg163[:21], inferred=True)])
    forward = g.input(ident + '_forward', 'TruSeq forward role, shown as a compatible RP1 reference',
                      K.OLIGO, state=rp1, inferred=True,
                      source='Illumina Adapter Sequences 1000000002694 v00; conditional comparator')
    rpi = Construct([
        Segment('Reference RPI P7 tail', P7, inferred=True),
        Segment('Reference RPI index', 'N' * 6, placeholder=True,
                feature=feature('mace.reference_index', 'sample_index', 'unknown')),
        Segment('Reference RPI 3′ arm', TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ], name='TruSeq Small RNA RPI family reference')
    reverse = g.input(ident + '_reverse', 'TruSeq reverse role, shown as a compatible RPI reference',
                      K.OLIGO, state=rpi, inferred=True,
                      source='Illumina Adapter Sequences 1000000002694 v00, p. 18')
    mix = g.input(ident + '_master_mix', 'Phusion High-Fidelity PCR Master Mix (NEB M0530)',
                  K.MOLECULAR, source=g.authority)
    cycles = g.input(ident + '_cycles', 'Human library amplification: 18 PCR cycles',
                     K.CONDITION, source=g.authority)
    polymerase = g.product(ident + '_enzyme', 'Polymerase contribution in the named Phusion mix',
                          K.CATALYST)
    remaining_mix = g.product(ident + '_master_mix_remainder',
                              'Other contributions of the named Phusion master mix', K.MOLECULAR)
    g.react(ident + '_master_mix_roles', 'Identify the polymerase in the supplied Phusion mix',
            S.GENERIC, ((mix, R.TEMPLATE),), (polymerase, remaining_mix), changes_molecule=False,
            source=g.authority)
    joined_strand = template.state.strands['PG164 in adapter-bearing class'].segs
    reference = Construct(joined_strand, name='Selected Phi29-to-PG164 strand')
    contact = PrimerExtension(reference, rp1, len(rp1.segments[-1]),
                              'Conditional RP1 contact on the carried PG164 order. The selected '
                              'copy crosses the candidate seal and retains the PG162-derived interval.')
    first_copy = contact.product('Conditional RP1-founded strand')
    rpi_contact = PrimerExtension(first_copy, rpi, len(SOURCE_OLIGOS['PG161'][0]),
                                  'The RPI family shares a 21-base 3′ footprint with PG161 on the '
                                  'RP1-founded strand. Its adjacent base differs from PG162 and lies '
                                  'outside the verified contact.')
    indexed = rpi_contact.product('Conditional indexed PCR daughter')
    amplicons = Scene.duplex(indexed.segments, label='INFERRED — selected RP1/RPI duplex interval')
    amplicons.strand('companions', [role('Unassigned residual templates and reaction components')],
                     label='Other material present before cleanup')
    out = g.product(ident + '_product', label, K.MOLECULAR, state=amplicons)
    g.react(ident,label,S.PCR,((template,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),(remaining_mix,R.STRUCTURAL),(cycles,R.CONDITION)),(out,),geometry=StrandPCRGeometry(
                template.state, (
                    PCRStrandContact('PG164 in adapter-bearing class', forward.id, rp1, len(rp1.segments[-1])),
                ), "The reference RP1 3′ arm pairs to the published PG164 sequence carried in the "
                   "representative adapter-associated substrate. The RPI contact is on a derived "
                   "first copy. Native primer assignment and the actual adapter–insert seal remain open.",
            ))
    g.annotate(DetailView(ident, 'INFERRED — RP1 on the carried PG164 region',
                          contact.statement, state=contact))
    g.annotate(DetailView(ident, 'INFERRED — RPI on the conditional RP1 copy',
                          rpi_contact.statement, state=rpi_contact))
    return out
