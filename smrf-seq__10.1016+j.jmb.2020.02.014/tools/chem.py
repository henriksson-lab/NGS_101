"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, oligo, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from dumbbell import Dumbbell
from protocol_views import render_annotations
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from seqprimers import ReadContent, read_spec_table

    g = protocol_graph()
    states = g.materials
    plan = g.sequencing['rsii_library']
    workflow = Workflow(MolecularState('Illustrative native R-loop window in extracted NTERA-2 DNA',
                                       tuple(states['spiked_genomic'].state.rloop().rows())),
                        track_graph=False)
    workflow.react('Convert exposed cytosine in the displaced DNA strand',
                   states['bisulfite_product'].state.rloop().rows(),
                   name='Exposed original DNA with physical dU')
    workflow.react('Copy the treated DNA into a locus-specific PCR duplex',
                   states['amplified'].state.daughter().rows(),
                   name='Reference-oriented descendant carries T')
    workflow.react('Polish the ends and close the selected amplicon with SMRTbell hairpins',
                   states['rsii_library'].state.closed().rows(),
                   name='INFERRED — closed SMRTbell class',
                   note='The exact historical adapter sequences and occupied ligation junctions remain open.')
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>',
             '<h2>Sequencing readout</h2>',
             '<p>Repeated PacBio passes produce a consensus for each sequenced amplicon. '
             'C-to-T changes in the reference-oriented copy mark exposed cytosines in the '
             'original displaced DNA. The analysis uses the pattern to assign the strand.</p>',
             read_spec_table((ReadContent('PacBio polymerase read', 'Variable',
                                          'Repeated passes over both strands of a circularized PCR amplicon',
                                          plan.read_uses['Polymerase read']),), plan.limitation),
             panel(states['rsii_library'].state.closed().rows(),
                   caption='INFERRED — representative closed template with a copied footprint.')]
    parts.extend(('<h2>From the native R-loop to the sequenced amplicon</h2>',
                  workflow_panel(workflow),
                  '<details><summary>Full extraction, conversion and SMRTbell preparation</summary>',
                  workflow_panel(workflow_from_protocol_graph(g, 'rsii_library')),
                  info(SOURCE), info(CAVEAT),
                  '</details>', '<details><summary>FUS primer reference from the preprint</summary>',
                  *oligos(), '</details>',
                  '<details><summary>Conditional closed SMRTbell template</summary>',
                  render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details>', '</main>'))
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues or has explicit terminal fate',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    selected=FootprintDNA('ACCGC',frozenset({1,4}))
    c('Selected bisulfite chemistry is DNA C-to-U, preserving all positions',selected.chemical_dna,'AUCGU')
    c('Complementary firstDNA and reference-oriented descendant are distinct',(selected.first_copy,selected.reference_oriented_copy),('ACGAT','ATCGT'))
    c('PCR report does not alter original DNA chemical class',(selected.original_dna,selected.chemical_dna),('ACCGC','AUCGU'))
    c.raises('Cannot bisulfite-convert a supplied guanine as cytosine',lambda:FootprintDNA('ACCGC',frozenset({3})))
    c.raises('Cannot silently combine directlysis with S9.6 enrichment',lambda:graph_for_branch(True,True))
    c('Genomic bisulfite receives the actual spiked preparation',g.steps['bisulfite'].inputs[0].material,'spiked_genomic')
    c('Control physical class is retained through downstream population states',all(g.materials[k].state.control for k in ('spiked_genomic','bisulfite_product','amplified','pooled','library')),True)
    c('Control spike requires linearization then denaturation',g.steps['control_denaturation'].inputs[0].material,'linearized_control')
    c('Both separated control strand classes enter the genomic preparation',
      tuple(p.material for p in g.steps['control_spike'].inputs),
      ('restriction_cleanup', 'control_forward_strand', 'control_reverse_strand'))
    c('Optional S9.6 route does not assert a source-specified post-IP spike schedule','control_spike' in graph_for_branch(False,True).steps,False)
    c('Separate direct-lysis paragraph does not acquire an invented control spike','control_spike' in graph_for_branch(True,False).steps,False)
    c('Library QC and production draw on the same finished kit preparation',
      g.steps['library_qc'].inputs[0].material, 'library')
    c('Analytical sample is separate from the run input',
      g.terminals['library_qc_sample'].disposition, Disposition.QC)
    c('Source direct and optionalIP branches retain publication boundaries',all(graph_for_branch(a,b).publication_problems() for a,b in ((True,False),(False,True))),True)
    c.report()

def population(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other template strands, RNA/protein or reaction fragments; actual molecular recovery unquantified'),)))

def op(g,ident,label,kind,current,new_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(ident+'_reagent',reagent_label,reagent_kind)
    product=g.product(ident+'_product',label,K.MOLECULAR,state=new_state)
    kw={'reason':'Source operation established; exact molecular reaction geometry and population fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((current,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product

PAGE_FILE='smrf-seq.html'
TITLE='SMRF-seq'
NOTES='01_smrf-seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.jmb.2020.02.014">Defining article</a>; Associated accepted-manuscript PMC7669280 Methods122–148 and Results52–69; linked published supporting originals gated'
CAVEAT='Nondenaturing bisulfite selects exposed DNA C-to-U chemical footprints; PCR-derived reference-orientedC-to-T is not physical RNA mutation or loss. Genomic DNA extraction follows the cited DRIP procedure with the study’s shortened proteinase K treatment. Optional S9.6 handling remains unresolved. Historical PacBio001-143-835-08 and original primerTableS2 remain unreviewed/gated. Direct-lysis conversion is a distinct source branch withD5020, not interchangeable withD5030extracted-DNA branch.'


FUS_V1_PRIMERS = (
    ("FUS forward", "TTTCACATTTGCATTTTCTCTGTT"),
    ("FUS reverse", "GAAAACTCTCTACCTTCCTGATCG"),
)
FUS_V1_TABLE = "https://www.biorxiv.org/content/10.1101/640094v1.supplementary-material"


def oligos():
    """Version-qualified reference for the FUS locus shown in both papers."""
    return [
        info(f'<a href="{FUS_V1_TABLE}">May 2019 preprint v1, Table S2, p. 12</a>. '
             'The accepted article also shows a native FUS amplicon in Figure 1. '
             'The published ordering table and exact template contact remain unresolved.'),
        *(oligo(name + " (preprint v1)", [Segment(name, seq)]) for name, seq in FUS_V1_PRIMERS),
    ]

@dataclass(frozen=True)
class FootprintDNA:
    original_dna:str
    converted:frozenset[int]
    def __post_init__(self):
        if not self.original_dna or set(self.original_dna)-set('ACGT') or not isinstance(self.converted,frozenset) or any(type(i)is not int or not 0<=i<len(self.original_dna) or self.original_dna[i]!='C' for i in self.converted):raise ValueError('explicit original DNA and selected actual cytosine positions required')
    @property
    def chemical_dna(self):return ''.join('U' if i in self.converted else b for i,b in enumerate(self.original_dna))
    @property
    def first_copy(self):return self.chemical_dna.translate(str.maketrans('ACGTU','TGCAA'))[::-1]
    @property
    def reference_oriented_copy(self):return revcomp(self.first_copy)

ILLUSTRATIVE_FOOTPRINT = FootprintDNA('C', frozenset({0}))


@dataclass(frozen=True)
class SMRFPopulation:
    stage:str
    control:bool=False

    def rloop(self):
        original = self.stage in {'native', 'restricted'}
        sc = Scene()
        sc.strand('template DNA', (Segment('Helical flank 1', 'XXXX', placeholder=True),
                                    Segment('Template G', 'G'),
                                    Segment('Helical flank 2', 'XXXX', placeholder=True)),
                  label='RNA-paired genomic DNA strand')
        exposed = Segment('Displaced DNA footprint position',
                          ILLUSTRATIVE_FOOTPRINT.original_dna if original
                          else ILLUSTRATIVE_FOOTPRINT.chemical_dna,
                          note='Physical cytosine' if original else 'Physical deoxyuridine')
        sc.anneal('displaced DNA',
                  (Segment('Opposite flank 2', 'XXXX', placeholder=True), exposed,
                   Segment('Opposite flank 1', 'XXXX', placeholder=True)),
                  to='template DNA', pair=(exposed.name, 'Template G'),
                  unpaired=(exposed.name,), above=True,
                  label='Displaced native DNA strand at the footprint')
        sc.mark('displaced DNA', exposed.name, 'Unpaired at the footprint position')
        sc.anneal('hybrid RNA', (Segment('Illustrative paired RNA C', 'C'),),
                  to='template DNA', pair=('Illustrative paired RNA C', 'Template G'),
                  label='Illustrative original RNA:DNA contact')
        return sc

    def daughter(self):
        return Scene.duplex((
            Segment('Copied flank toward 5′', 'XXXX', placeholder=True),
            Segment('Reference-oriented PCR product at the footprint',
                    ILLUSTRATIVE_FOOTPRINT.reference_oriented_copy),
            Segment('Copied flank toward 3′', 'XXXX', placeholder=True),
        ), label='PCR product at an illustrative converted position')

    def closed(self):
        return Dumbbell(
            Construct(self.daughter().strands['top'].segs), 'N' * 12, 'N' * 12,
            name='Conditional closed SMRTbell template', insert_overhang='', adapter_overhang='',
            junction_unavailable=True)

    def scene(self):
        if self.stage not in {'native','restricted','bisulfite','amplified','polished','library'}:raise ValueError('unsupported SMRF-seq population')
        sc=Scene()
        sc.strand('dna',[role('original looped-out genomic strand with selected exposed C-to-U class; full desulfonation intermediates unassembled' if self.stage in {'bisulfite','amplified','polished','library'} else 'original genomic DNA strands with native R-loop class; no coordinates assigned')],label='original genomic DNA')
        sc.strand('paired_dna',[role('other original genomic DNA including hybrid-paired strand; no ideal protection or conversion rate asserted')],label='other original DNA')
        sc.strand('rna',[role('original hybrid-associated RNA and possible residual/degraded RNA; no physical RNA deletion by DNA bisulfite/PCR assumed')],label='RNA-associated material')
        if self.stage == 'polished':
            daughter = self.daughter()
            parts = daughter.strands['top'].segs
            partner = daughter.strands['bottom'].segs
            sc.strand('daughter', parts, label='Selected blunt PCR amplicon; terminal groups unassigned')
            sc.anneal('daughter_partner', partner, to='daughter',
                      pair=(partner[-1].name, parts[0].name), label='Paired genomic-copy interval')
        elif self.stage in {'amplified','library'}:
            sc.strand('daughter',[role('selected PCR descendant duplexes; DNA-U copying yields reference-orientedT calls, no remaining uracil required in descendants')],label='daughter DNA, independent molecules')
        if self.control:sc.strand('plasmid_control',[role('source linearized/denatured plasmid spike and possible descendants; conversion, recovery and any copying unassembled')],label='source plasmid-control material')
        sc.strand('other',[role('other nucleic acids, protein/reagent fragments and possible background; recovery unquantified')],label='other physical material')
        return sc

    def rows(self):
        return self.scene().rows()

def graph_for_branch(direct=False,enriched=False):
    if direct and enriched:raise ValueError('source direct-conversion branch is not the extracted-DNA S9.6 enrichment branch')
    g=ProtocolGraph(TITLE+' — '+('directlysis' if direct else 'extractedDNA')+(' S9.6-enriched' if enriched else ''),authority=SOURCE,representation='published_instance')
    current=g.input('cells','source NTERA-2 cells; extracted and direct-conversion branches are separate preparations',K.MOLECULAR,state=SMRFPopulation('native'),primary=True)
    if direct:
        current=cleanup(g,'pellet','Source approximately30000cells pelleted and resuspended in1mlDPBS',current,current.state)
        lysate = op(g, 'direct_lysis', 'Lyse the resuspended cells with M-Digestion buffer',
                    S.EXTRACTION, current, current.state, "1× final M-Digestion buffer in Zymo D5020 Procedure B")
        current = op(g, 'direct_proteolysis', 'Digest lysate proteins before direct conversion',
                     S.DEPROTEINIZATION, lysate, lysate.state,
                     'Kit proteinase K, 25 min at 37 °C', K.CATALYST, R.CATALYST)
        reagent='source D5020direct sodiumbisulfite37C3.5h, gentle rotation; downstream manufacturer procedure unreviewed'
    else:
        extraction_source = "Malig et al. Methods, with lysis and extraction delegated to Sanz and Chédin 2019 steps 3–9"
        lysis = g.input("drip_lysis", "TE and SDS cell lysis medium", K.CONDITION, source=extraction_source)
        protease = g.input("drip_proteinase_k", "Proteinase K for the study's shortened 2 h incubation",
                           K.CATALYST, source=extraction_source)
        lysate = g.product("dna_extraction_product", "Deproteinized genomic lysate",
                           K.MOLECULAR, state=current.state)
        g.react("dna_extraction", "Lyse cells and digest associated proteins before extracting nucleic acids",
                S.DEPROTEINIZATION, ((current, R.TEMPLATE), (lysis, R.CONDITION), (protease, R.CATALYST)),
                (lysate,), source=extraction_source)
        aqueous = cleanup(g, "drip_aqueous", "Recover the aqueous phase after phenol/chloroform/isoamyl alcohol extraction",
                          lysate, lysate.state)
        precipitated = cleanup(g, "drip_precipitate", "Precipitate the aqueous DNA with sodium acetate and ethanol and transfer the precipitate",
                               aqueous, aqueous.state)
        current = cleanup(g, "drip_recovered", "Wash the precipitate in ethanol, dry and resuspend the retained DNA in TE",
                          precipitated, precipitated.state)
        current=op(g,'restriction','Source target-flanking REs80–120U overnight37C; fragments no more15kb',S.DIGESTION,current,SMRFPopulation('restricted'),'source study-specific restriction enzymes; exact locus sets in gated original tables',K.CATALYST,R.CATALYST)
        current=cleanup(g,'restriction_cleanup','Source1xAMPure after restriction digestion',current,current.state)
        if enriched:
            antibody=g.input('s96','source antiRNA:DNAhybridS9.6 immunoprecipitation per directly citedDRIP original',K.SELECTION)
            selected=g.product('selected','source S9.6-enriched hybrid-containing DNA; no perfect specificity',K.MOLECULAR,state=current.state)
            other=g.product('other_ip_fraction','unselected IP fractions, exact further disposition unassembled',K.MOLECULAR,state=population('other DNA/RNA; no physical disappearance asserted'))
            g.react('s96_enrich','Source optionalS9.6 enrichment before bisulfite, not mandatory',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(antibody,R.SELECTION)),(selected,other))
            g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Detailed source-cited DRIP wash/elution/disposal remains unreviewed.'));current=selected
        reagent='source ZymoD5030conversion reagent37C2h, gentle rotation, NO prior DNA denaturation'
    if not direct and not enriched:
        control=g.input('control_plasmid','Source positive-control plasmid stock; actual identity, whole sequence and amount unassembled',K.MOLECULAR)
        linear=g.product('linearized_control','Source linearized control plasmid; actual restriction enzyme, junctions and end geometry unassembled',K.MOLECULAR)
        g.react('control_linearization','Source positive-control plasmid linearization; no enzyme or end recipe invented',S.MAGIC,((control,R.TEMPLATE),),(linear,),reason='Associated Methods138 explicitly specifies a linearized control; exact production chemistry unreviewed.')
        condition = g.input('control_denaturation_condition',
                            'Positive-control denaturation conditions are unresolved', K.CONDITION)
        strands = []
        for orientation in ('forward', 'reverse'):
            strand = g.product(
                'control_' + orientation + '_strand',
                'Separated positive-control plasmid strand: ' + orientation,
                K.MOLECULAR)
            strands.append(strand)
        g.react('control_denaturation', 'Denature the linearized positive-control plasmid',
                S.STRAND_SEPARATION, ((linear, R.TEMPLATE), (condition, R.CONDITION)),
                strands, reason='The accepted manuscript specifies denaturation but leaves its conditions open.')
        spiked = g.product('spiked_genomic', 'Genomic substrate with denatured plasmid control',
                           K.MOLECULAR, state=SMRFPopulation('restricted', control=True))
        g.react('control_spike', 'Add the denatured plasmid control to the genomic preparation',
                S.POOL, ((current, R.TEMPLATE), *((strand, R.TEMPLATE) for strand in strands)),
                (spiked,))
        current=spiked
    current=op(g,'bisulfite','Source non-denaturing DNA bisulfite; selected exposed C-to-U chemical footprints',S.CHEMICAL_CONVERSION,current,SMRFPopulation('bisulfite',control=not direct and not enriched),reagent)
    current=op(g,'desulfonate','Source kit desulfonation; exact historical conditions unreviewed',S.CHEMICAL_CONVERSION,current,current.state,'source D5020orD5030manufacturer desulfonation instruction; selected branch retained')
    current=cleanup(g,'bisulfite_recovery','Source kit sample recovery after desulfonation; detailed vendor operation unassembled',current,current.state)
    f=g.input('forward','source locus-specificTableS2forward primer, exact gated sequence unreviewed',K.OLIGO)
    r=g.input('reverse','source locus-specificTableS2reverse primer, exact gated sequence unreviewed',K.OLIGO)
    enzyme = g.input('phusion_u', 'Phusion U DNA polymerase (F555S)', K.CATALYST)
    buffer = g.input('locus_pcr_buffer', 'Separate PCR buffer, 1× final', K.CONDITION)
    dntps = g.input('locus_pcr_dntps', 'Separate dNTP addition', K.MOLECULAR)
    water = g.input('locus_pcr_water', 'PCR-grade water to the reported final volume', K.CONDITION)
    program = g.input('locus_pcr_program', '30–35 cycles with a locus-specific annealing temperature',
                      K.CONDITION)
    amplified=g.product('amplified','source2–4kb locus amplicons plus original/carryover material',K.MOLECULAR,state=SMRFPopulation('amplified',control=not direct and not enriched))
    g.react('pcr','Source uracil-tolerant PhusionU locusPCR; original DNA/RNA not physically erased',S.PCR,((current,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST),
            (buffer,R.CONDITION),(dntps,R.STRUCTURAL),(water,R.CONDITION),(program,R.CONDITION)),
            (amplified,),geometry=PCRGeometry.unavailable(current.state.scene(),
                reason='The recovered bisulfite-treated population is the locus-PCR precursor. Exact locus-specific primer landings remain unassigned.'))
    current=cleanup(g,'pcr_cleanup','Source1xAMPure after PCR',amplified,amplified.state)
    other=g.input('other_amplicons','source other nonoverlapping amplicons, less20products per run; equal amounts',K.MOLECULAR,state=population('independently prepared source target amplicons'))
    pooled=g.product('pooled','source pooled nonoverlapping amplicons; no synthetic sample index assumed',K.MOLECULAR,state=SMRFPopulation('amplified',control=not direct and not enriched))
    g.react('pool','Source equal-amount amplicon pool',S.POOL,((current,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,))
    current=cleanup(g,'concentrate','Source1–2µg pooled PCRproducts concentrated with1xAMPure',pooled,pooled.state)
    comparator = 'Malig and Chedin, §3.5 and Note 9 (version 1, adapted from PacBio 001-143-835-08)'
    end_prep = g.input('pacbio_end_prep', 'Historical SMRTbell end-polishing supplies',
                       K.CATALYST, source=comparator)
    polished = g.product('pacbio_polished', 'Representative blunt-end amplicon preparation',
                         K.MOLECULAR, state=SMRFPopulation('polished',control=not direct and not enriched),
                         inferred=True, source=comparator)
    g.react('polish_pacbio_ends', 'INFERRED — polish PCR product ends before blunt ligation',
            S.END_REPAIR, ((current,R.TEMPLATE),(end_prep,R.CATALYST)),
            (polished,), source=comparator)
    recovered = cleanup(g,'pacbio_end_cleanup','Recover end-repaired amplicons with 0.8× AMPure',
                        polished, polished.state)
    hairpins = g.input('pacbio_hairpins', 'Historical blunt SMRTbell hairpin adapter',
                       K.ADAPTER, inferred=True, source=comparator)
    ligase = g.input('pacbio_ligase', 'Historical SMRTbell ligation supplies',
                     K.CATALYST, source=comparator)
    ligation = g.product('pacbio_ligation_mixture', 'Ligation mixture with a closed SMRTbell class',
                         K.MOLECULAR, state=SMRFPopulation('library',control=not direct and not enriched),
                         inferred=True, source=comparator)
    g.react('smrtbell_boundary', 'INFERRED ends — ligate SMRTbell hairpins at the reported 25 °C for 1 h',
            S.LIGATION, ((recovered,R.TEMPLATE),(hairpins,R.STRUCTURAL),(ligase,R.CATALYST)),
            (ligation,), geometry=reported_adapter_end(
                'SMRTbell hairpin', kind='blunt', inferred=True,
                substrate_scenes=(recovered.state.scene(),),
                statement='The same-authors comparator adapts the explicitly named historical '
                          'PacBio revision and describes blunt ligation. Study-specific adapter '
                          'bases, junction occupancy and amounts remain open.'), source=comparator)
    ligase_heat = g.input('pacbio_ligase_heat', 'Ligase inactivation before nuclease treatment',
                           K.CONDITION, inferred=True, source=comparator)
    inactivated = g.product('pacbio_inactivated_ligation', 'Ligation products after ligase inactivation',
                             K.MOLECULAR, state=ligation.state, inferred=True, source=comparator)
    g.react('pacbio_inactivate_ligase', 'INFERRED — inactivate ligase before treating unclosed DNA',
            S.THERMAL_TREATMENT, ((ligation,R.TEMPLATE),(ligase_heat,R.CONDITION)),
            (inactivated,), source=comparator)
    exonuclease_iii = g.input('pacbio_exo_iii', 'Reference Exonuclease III',
                              K.CATALYST, inferred=True, source=comparator)
    exonuclease_vii = g.input('pacbio_exo_vii', 'Reference Exonuclease VII',
                               K.CATALYST, inferred=True, source=comparator)
    treated = g.product('pacbio_nuclease_treated', 'Nuclease-treated ligation mixture',
                        K.MOLECULAR, state=ligation.state, inferred=True, source=comparator)
    g.react('pacbio_digest_open', 'INFERRED — treat remaining unclosed molecules before bead recovery',
            S.DIGESTION, ((inactivated,R.TEMPLATE),(exonuclease_iii,R.CATALYST),
                          (exonuclease_vii,R.CATALYST)), (treated,), source=comparator)
    g.declare_reviewed_scope((ligase_heat.id, 'pacbio_inactivate_ligase', exonuclease_iii.id,
                              exonuclease_vii.id, 'pacbio_digest_open'),
                             comparator + ', steps 12–15; native stocks unresolved.')
    closed_reference = recovered.state.closed()
    g.annotate(DetailView(
        treated.id, 'INFERRED — closed SMRTbell class after nuclease treatment',
        'The two hairpins connect the paired insert in the selected closed class. '
        'The exact hairpin sequences, junction occupancy and recovery remain open.',
        state=closed_reference))
    library_beads = g.input('pacbio_final_beads', 'Study 0.8× AMPure for library cleanup', K.SELECTION)
    library = g.product('library', 'Recovered SMRTbell preparation', K.LIBRARY,
                        state=treated.state, inferred=True, source=comparator)
    excluded = g.product('pacbio_cleanup_waste', 'Excluded final bead-cleanup fractions', K.WASTE)
    g.react('pacbio_cleanup', 'Recover ligated material by the study bead cleanup', S.CLEANUP,
            ((treated,R.TEMPLATE),(library_beads,R.SELECTION)), (library,excluded))
    g.discard(excluded, 'Physical cleanup fractions; class-specific recovery remains open.')
    assessed = g.product('assessed_library', 'Production SMRTbell library after analytical sampling',
                         K.LIBRARY, state=library.state)
    qc_sample = g.product('library_qc_sample', 'SMRTbell quantification and size-check sample',
                          K.QC, state=library.state)
    g.react('library_qc', 'Take SMRTbell library material for quantification and size confirmation',
            S.SPLIT, ((library, R.TEMPLATE),), (assessed, qc_sample), changes_molecule=False,
            source='PMC7669280 accepted manuscript, Methods: SMRTbell library construction')
    g.mark_terminal(Terminal(qc_sample.id, Disposition.QC,
                             'Gel electrophoresis or Agilent 2100 Bioanalyzer; aliquot size unassigned.'))
    binding_source = 'PacBio Template Preparation and Sequencing Guide, pp. 29–33, comparator'
    sequencing_primer = g.input('smrtbell_primer', 'PacBio sequencing-primer stock, exact study order open',
                               K.OLIGO, inferred=True, source=binding_source)
    primed = g.product('primer_annealed_library', 'Representative primer-annealed SMRTbell library',
                       K.MOLECULAR, state=assessed.state, inferred=True, source=binding_source)
    g.react('anneal_sequencing_primer', 'INFERRED — anneal sequencing primer to the SMRTbell',
            S.HYBRIDIZATION, ((assessed, R.TEMPLATE), (sequencing_primer, R.STRUCTURAL)),
            (primed,), source=binding_source)
    polymerase = g.input('sequencing_polymerase', 'Source-compatible PacBio sequencing polymerase',
                         K.MOLECULAR, inferred=True, source=binding_source)
    bound = g.product('polymerase_bound_library', 'Representative polymerase-bound SMRTbell library',
                      K.LIBRARY, state=primed.state, inferred=True, source=binding_source)
    g.react('bind_sequencing_polymerase', 'INFERRED — bind polymerase after primer annealing',
            S.BINDING, ((primed, R.TEMPLATE), (polymerase, R.STRUCTURAL)), (bound,),
            changes_molecule=False, source=binding_source)
    g.declare_reviewed_scope((sequencing_primer.id, polymerase.id, 'anneal_sequencing_primer',
                              'bind_sequencing_polymerase', bound.id), binding_source)
    run_source = 'PMC7669280 accepted manuscript, Methods: SMRTbell library construction'
    instrument = g.input('pacbio_rsii', 'PacBio RS II, six-hour movie', K.CONDITION,
                         source=run_source)
    acquired = g.product('rsii_library', 'SMRTbell library submitted for RS II acquisition',
                         K.LIBRARY, state=bound.state, inferred=True)
    g.react('submit_rsii_library', 'Submit the SMRTbell library for RS II sequencing',
            S.GENERIC, ((bound, R.TEMPLATE), (instrument, R.CONDITION)), (acquired,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_rsii_library', acquired.id), run_source)
    g.sequence(acquired, SequencingPlan(
        acquired_roles=('Polymerase read',),
        read_uses={'Polymerase read': 'Generate circular consensus for deduplication, bisulfite alignment '
                                     'and conversion-based strand assignment.'},
        limitation='The published library construction Methods report six-hour PacBio RS II movies. '
                   'GSM3772631 identifies a combined NTERA-2 SMRTbell library, '
                   'with RS II run SRR9080436. Its single variable-length archive field averages '
                   '2,612.41 bases across the pooled targets. Individual loci remain unassigned. '
                   'The historical loading, '
                   'occupied primer and polymerase geometry remain open.',
    ))
    g.declare_reviewed_scope(('library_qc', assessed.id),
                             'PMC7669280 Methods, SMRTbell library construction, line 148')
    g.declare_reviewed_scope(
        ('cells', 'bisulfite_reagent', 'bisulfite', 'desulfonate_reagent', 'desulfonate',
         'bisulfite_recovery_condition', 'bisulfite_recovery_step'),
        'PMC7669280 Methods lines 126 and 138–140. The two conversion variants '
        'are specified separately and detailed kit revisions remain open.',
    )
    if direct:
        g.declare_reviewed_scope(
            ('pellet_condition', 'pellet_step', 'direct_lysis_reagent', 'direct_lysis',
             'direct_proteolysis_reagent', 'direct_proteolysis'),
            'PMC7669280 Methods line 140, D5020 Procedure B with local changes.',
        )
    else:
        g.declare_reviewed_scope(
            ('drip_lysis', 'drip_proteinase_k', 'dna_extraction', 'drip_aqueous_condition',
             'drip_aqueous_step', 'drip_precipitate_condition', 'drip_precipitate_step',
             'drip_recovered_condition', 'drip_recovered_step', 'restriction_reagent',
             'restriction', 'restriction_cleanup_condition', 'restriction_cleanup_step'),
            'PMC7669280 Methods line 130 and cited Sanz and Chédin 2019 steps 3–9; '
            'the local protease incubation is shortened. The native restriction orders remain open.',
        )
        if enriched:
            g.declare_reviewed_scope(('s96', 's96_enrich'),
                                     'PMC7669280 Methods line 130, optional S9.6 capture.')
        else:
            g.declare_reviewed_scope(
                ('control_plasmid', 'control_linearization', 'control_denaturation_condition',
                 'control_denaturation', 'control_spike'),
                'PMC7669280 Methods line 138, denatured linear plasmid control. '
                'Exact control identity, production details and fate remain open.',
            )
    g.declare_reviewed_scope(
        ('forward', 'reverse', 'phusion_u', 'locus_pcr_buffer', 'locus_pcr_dntps',
         'locus_pcr_water', 'locus_pcr_program', 'pcr', 'pcr_cleanup_condition',
         'pcr_cleanup_step'),
        'PMC7669280 Methods line 144 establishes PCR stock roles and recovery. '
        'The published locus-specific oligo orders remain open.',
    )
    g.declare_reviewed_scope(
        ('other_amplicons', 'pool', 'concentrate_condition', 'concentrate_step',
         'pacbio_final_beads', 'pacbio_cleanup'),
        'PMC7669280 Methods line 148, pooled amplicons and modified bead recovery.',
    )
    g.declare_reviewed_scope(
        ('pacbio_end_prep', 'polish_pacbio_ends', 'pacbio_end_cleanup_condition',
         'pacbio_end_cleanup_step', 'pacbio_hairpins', 'pacbio_ligase', 'smrtbell_boundary'),
        comparator + ', steps 7–12 and local differences in PMC7669280 Methods line 148.',
    )
    g.add_source_item(SourceItem(
        'gated_si', 'Published locus primer orders in Table S2 and original supporting files',
        'The associated manuscript Results, Fig. 1 and Methods line 144 identify the human FUS '
        'native-primer PCR and delegate oligo orders to Table S2. The May 2019 preprint Table S2 '
        'gives FUS orders for that revision. The published supplement remains inaccessible, so '
        'the exact published primer stock and its template contacts remain unassigned.'))
    g.add_source_item(SourceItem('pending_vendor','Exact PacBio001-143-835-08, ZymoD5030/D5020 and optional DRIP enrichment','Main Methods 130/138/140/148; vendor editions and source-specific optional capture workup need review.'))
    return g

def protocol_graph():return graph_for_branch()
