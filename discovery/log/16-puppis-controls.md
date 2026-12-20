# Puppis matched controls · frozen 2026-12-18 UTC

Question | How often would a field centered on a similarly bright star contain a faint neighbor resembling the Puppis companion by chance? Freeze the following before any new query.

Evidence | In the cached [offset table](../../doubles/offset_matches.csv) 63 true rows and one shifted row pass separation ≤6″, proper-motion difference <1 mas/yr and primary parallax difference <3 combined formal errors. All seven tight positives pass, including 3033874742246494848 / 3033874742246495744. The table stores matches only. Its 157 true and 35 shifted rows are not trial denominators.

Check | Run the code below from the repository root. The cached 33–720″ annulus with G < 18 contains 2,122 usable stars. At the same motion and three-sigma cuts the count changes from zero to one with weighted parallax. The cached table lacks the photometry needed to test the brightness cut on all seven positives. The Puppis secondary itself has G = 17.586.

Decision | Count distinct eligible centers with at least one qualifying neighbor divided by all eligible centers including zeros. Exclude both Puppis IDs. Use the same Gaia release as the cached astrometry. Select centers 120–600″ from the primary with G within 1 mag of 10.852528 and a G < 18 source count in the 33–90″ annulus within 25% of the primary's count. Sort by absolute brightness difference then numeric source ID. Greedily retain up to 100 centers spaced >12″ apart. Freeze centers before testing neighbors. Record incomplete cones separately and do not treat them as zeros.

Next | Run a cached pilot first. Check complete spatial and magnitude coverage. Exclude each center itself. Require separation ≤6″, 17.086 ≤ G < 18, finite motion and positive parallax error. Hold the Puppis primary's motion and parallax fixed for every test to isolate local field contamination. Use the above motion and parallax thresholds. Repeat on identical centers with the pair-weighted parallax and 0.03 mas reference error from field.py. Report a 95% Wilson interval for each count as descriptive only because of spatial dependence. A hit fraction ≥1% weakens the rare-alignment interpretation, and a zero with upper limit ≥1% cannot support a sub-percent claim. Report the number of unresolved or missing astrometric measurements. No binding probability follows.

~~~powershell
@'
import csv
from discovery.field import compare
with open('doubles/offset_matches.csv') as f:
    rows=list(csv.DictReader(f))
hits=[r for r in rows if float(r['sep'])<=6 and float(r['dpm'])<1 and float(r['sigma'])<3]
assert [sum(r['field']==f for r in hits) for f in ('true','shifted')]==[63,1]
assert sum(r['tight']=='True' for r in hits)==sum(r['tight']=='True' for r in rows)==7
assert any(r['primary']=='3033874742246494848' and r['other']=='3033874742246495744' for r in hits)
print([r for r in compare() if r[:3]==('annulus',18,1.0) and r[4]==3])
'@ | python -
~~~
