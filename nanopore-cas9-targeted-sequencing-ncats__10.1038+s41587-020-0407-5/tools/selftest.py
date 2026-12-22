#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import ncats as N
from chemdraw import revcomp
from checks import Check
c=Check(); c.section('nCATS source transcription')
g=N.GENOME
t=lambda n:g.get(n).top
c('Supplementary Table 1 gpx1_fwd1 spacer is the + strand before the left PAM',
  t('left Cas9 target PAM-distal 17 nt')+t('left cut-side spacer bases'),'GCAAGGAGGGGTCAATCACC')
c('Supplementary Table 1 gpx1_rev1 spacer is the - strand after the right PAM',
  revcomp(t('right cut-side spacer bases')+t('right Cas9 target PAM-distal 17 nt')),'TAACTTCACCTAGATCCTAT')
c('Both retained library strands show three source-derived bases at each end',
  (N.FINAL_LIBRARY.segments[2].top, N.FINAL_LIBRARY.segments[-3].top),('ACC','ATA'))
c('ONT Dorado 2.1.0 SQK-LSK109 front motif as printed', N.DORADO_FRONT, 'AATGTACTTCGTTCAGTTACGTATTGCT')
c('ONT Dorado 2.1.0 SQK-LSK109 rear motif as printed', N.DORADO_REAR, 'AGCAATACGTAACTGAACGAAGT')
c('old ends are non-ligatable after CIP',N.SELECTIVE_ENDS.old_ends_phosphorylated,False)
c.report()
