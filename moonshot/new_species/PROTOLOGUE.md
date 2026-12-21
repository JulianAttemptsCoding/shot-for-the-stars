# Draft protologues (SeqCode): two *Nitrosopumilus* species from the jellyfish *Cotylorhiza tuberculata*

DRAFT for expert review. Names are unregistered and unpublished, and have no standing until effectively published.

**Source:** both genomes were assembled by the Wellcome Sanger Institute Aquatic Symbiosis Genomics project from tissue of
the scyphozoan *Cotylorhiza tuberculata* (ToLID jsCotTube1, Spain; BioSamples SAMEA117994253/4). Both are the only
genomes in their GTDB R232 species clusters. They are 90.9% ANI to each other and 89.3% / 90.7% to *Nitrosopumilus
maritimus* SCM1, their closest named relative (skani). Because their closest relatives are free-living marine
ammonia oxidizers, "recovered from", not "symbiont of", is the accurate wording until host association is tested.

## Description of *Nitrosopumilus cotylorhizae* sp. nov.
*Nitrosopumilus cotylorhizae* (co.ty.lo.rhi'zae. N.L. gen. n. *cotylorhizae*, of *Cotylorhiza*, the genus of the jellyfish
from which the type genome was recovered).

Known from its genome sequence only. The genome is a single complete contig of 1,588,109 bp:
- G+C content 33.9 mol%; CheckM2 completeness 99.51%, contamination 0.04%.
- One copy each of the 5S, 16S and 23S rRNA genes; tRNAs for 19 amino acids; about 1,900 predicted proteins;
  coding density 91.9%.
- Encodes ammonia monooxygenase subunits A, B and C, an ammonium transporter, multicopper oxidases, a urea ABC
  transporter (no urease), cobalamin biosynthesis, and enzymes of the 3-hydroxypropionate/4-hydroxybutyrate CO₂
  fixation cycle.
- Inferred to be an aerobic, chemolithoautotrophic ammonia oxidizer.

The type genome is GCA_965262695.1 (= GCF_965262695.1), recovered from *Cotylorhiza tuberculata* (Mediterranean, Spain).

## Description of *Nitrosopumilus medusicola* sp. nov.
*Nitrosopumilus medusicola* (me.du.si'co.la. N.L. n. *medusa*, jellyfish; L. suff. *-cola*, dweller; N.L. n. *medusicola*,
jellyfish dweller). Check the formation with a SeqCode curator; *cotylorhizicola* is a fallback.

Known from its genome sequence only. The genome is 1,723,528 bp in 3 contigs:
- G+C content 33.8 mol%; CheckM2 completeness 99.61%, contamination 0.02%.
- One copy each of the 5S, 16S and 23S rRNA genes; tRNAs for 19 amino acids; about 2,070 predicted proteins.
- Gene content for nitrogen and carbon metabolism matches *N. cotylorhizae*, including *amoABC*.
- 90.9% ANI to *N. cotylorhizae*.

The type genome is GCA_965263415.1 (= GCF_965263415.1), from the same host sample.

## Phylogeny and 16S rRNA (`placement_16s.py`)
- **GTDB R232 archaeal tree** (species representatives):
  - *N. medusicola* is sister to *N. maritimus* (support 60; patristic distance 0.014).
  - *N. cotylorhizae* is sister to the unnamed *Nitrosopumilus* sp016125975 (support 38). Its nearest named species are
    *N. piranensis* (0.025) and *N. maritimus* (0.027).
- **16S rRNA** (1,471 bp, from the RefSeq annotation):
  - 99.66% (*cotylorhizae*) and 99.73% (*medusicola*) identity to *N. maritimus*; 99.39% to each other.
  - 16S is known to be too conserved to separate *Nitrosopumilus* species, so the species boundary rests on ANI
    (89–91% < 95%), as in the SeqCode and GTDB.
- **Ecology caveat:** both nest among free-living marine *Nitrosopumilus*. The genomes may come from seawater or mucus
  carried with the jellyfish rather than from a stable symbiont. The descriptions must say so.

## Still to do before submission
- AAI to *N. maritimus* SCM1 and *N. piranensis* D3C.
- A fuller metabolic comparison with *N. maritimus*.
- Read coverage relative to the host, from the ASG raw reads.
