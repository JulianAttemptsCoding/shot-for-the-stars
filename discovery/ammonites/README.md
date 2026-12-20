# Can the Polish and German rib patterns be distinguished?

**The photographs alone do not settle this.** One measure finds more small bends on the putative form in both countries. A second measure that follows texture across a longer arc usually gives the opposite result and often fails on damaged surfaces. Neither resolves individual primary ribs confidently enough to support a taxonomic diagnosis.

[View the trace overlay](audit.png) · [See all 270 settings](sensitivity.csv) · [Reproduce the measurements](rib_audit.py)

## What is already known

[Machalski 2005, pp. 676–679, Figs 15 and 18](https://www.app.pan.pl/archive/published/app50/app50-653.pdf#page=24) described an unnamed group near *Hoploscaphites pungens* and *H. schmidi*. The author proposed that flexuous ribs might distinguish a new species and explicitly discussed variation and preservation. Credit for identifying that possibility belongs to that work. [Jagt et al. 1999, p. 141](https://www.vliz.be/imisdocs/publications/276869.pdf#page=9) had put the two German examples together. A [2008 review](https://www.vliz.be/imisdocs/publications/252511.pdf#page=2) kept specimen 178 separate informally. A targeted search for the combination and these numbers found no definitive subsequent name. Names and collection numbers can change, so this cannot establish novelty.

| Comparison | Candidate | Reference in Fig. 15 | Interpretation |
|---|---|---|---|
| Chełm, Poland | ZPAL Am. 12/706, 18C, published span 54 mm | ZPAL Am. 12/707, 15B2, measured span 54.6 mm | Same level III and overlapping preserved size. Fig. 14G is the same reference specimen. |
| Hemmoor, Germany | NLfB kma 178, 18A2, measured span 46.4 mm | NLfB kma 180, 15A1, measured span 51.4 mm | Same locality, different stratigraphic intervals. The reference has an open fracture. |
| Gudumholm, Denmark | MGUH 27745, 18B2, plaster cast | No local control | Maximum image extent of 49.2 mm is close to the published 48 mm. The measurements may use different endpoints. |

The Polish candidate is embedded in matrix. Its complete outer outline cannot be isolated by the black background rule. A shoulder bearing small ridges can also be mistaken for multiple primary ribs. Equal projected radii are an approximation to similar growth stages. Neither matched ontogenetic age nor equal 3D orientation is demonstrated.

## What was tested

Run `python -X utf8 discovery/ammonites/rib_audit.py` with PyMuPDF, requests, NumPy, SciPy, OpenCV and Matplotlib. The program retrieves the [open paper](https://www.app.pan.pl/article/item/app50-653.html), verifies its SHA-256 digest, uses the two printed 10 mm bars separately and applies the vertical reversal of the native photos. Image credit for the overlay goes to M. Machalski (2005), Acta Palaeontologica Polonica 50, 653–696. It contains crops, added traces and labels. The original PDF is unmodified.

* A local direction tensor follows lines of similar shading from mid-radius in both directions. The longest perpendicular distance to the end-to-end chord divided by that chord length measures bending over 9 mm of radial growth. At least 15 of 61 seeds must survive the coherence, continuity and slope checks. The tracks are correlated samples of the photograph, **not** counts of distinct ribs.
* The second measure uses the absolute directional derivative of that orientation along itself in inverse mm. This retains short coherent fragments. It shares the same image gradients and is sensitive to small surface pits. It excludes additional rectangles around breaks or damage and requires 25% usable coverage. It is a complementary measure, not independent replication.
* The initial 10–19 mm band gave 27 versus 14 valid paths for Poland and 11 versus 50 for Germany. Both comparisons failed the 15-track rule. The local values were 0.126 versus 0.108 and 0.134 versus 0.124 per mm, with only 29% usable coverage for 178. Neither single result warrants a ranking.
* The sensitivity grid combines three radial ranges (8–17, 10–19, 12–21 mm), three smoothing choices, five coil centers including shifts of about 1 mm, three angle offsets and two coherence thresholds. The same settings are applied to all photographs. Windows were selected visually. Neither statistically independent replicates nor random samples of the original populations are available.

| Candidate minus reference | Settings with sufficient coverage | Higher in candidate | Median difference | Range |
|---|---:|---:|---:|---:|
| Poland, long paths | 95/270 | 19/95 | −0.0625 | −0.1263 to 0.0369 |
| Germany, long paths | 37/270 | 11/37 | −0.0104 | −0.0317 to 0.0865 |
| Poland, local curvature per mm | 246/270 | 192/246 | +0.0089 | −0.0263 to 0.0329 |
| Germany, local curvature per mm | 130/270 | 97/130 | +0.0102 | −0.0312 to 0.0449 |

In the outer band the German median local difference reverses to −0.0103 per mm. In simulated ridges with no projection the long-path statistic separates straight, moderate and strong curvature (0.002, 0.111, 0.191) through rotation, mirror reversal and contrast reversal. Compressing one axis by 18% increased the moderate median to 0.138 and reduced acceptance of strong curves to 52%. This failed the original expectation of at least 60% coverage. The tilt case is retained as a documented stress test. Excluding it would hide a real limitation of this approach.

**Decision** — Keep the published hypothesis unresolved. For a defensible test, the next evidence would be higher-resolution views of the same flanks, independently marked homologous primary ribs, and several additional shells of both forms from the same interval. No new species or right to name one is claimed.
