"""Revised research draft using the local manuscript's typography and margins."""
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
import csv

doc=Document('JDSO_manuscript.docx')
for e in list(doc._element.body):
    if not e.tag.endswith('sectPr'):
        doc._element.body.remove(e)

from docx.oxml.ns import qn
cols=doc.sections[0]._sectPr.find(qn('w:cols'))
if cols is not None:
    cols.clear()
    cols.set(qn('w:num'),'1')

def para(txt,bold=False,size=11,center=False):
    p=doc.add_paragraph()
    p.paragraph_format.space_after=Pt(6)
    if center:
        p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    r=p.add_run(txt)
    r.bold=bold
    r.font.name='Times New Roman'
    r.font.size=Pt(size)
    return p

def table(rows):
    t=doc.add_table(rows=0,cols=len(rows[0]))
    t.style='Table Grid'
    for col in t.columns:
        col.width=Inches(6.6/len(rows[0]))
    for i,row in enumerate(rows):
        for c,s in zip(t.add_row().cells,row):
            p=c.paragraphs[0]
            p.paragraph_format.space_after=Pt(3)
            p.paragraph_format.space_before=Pt(3)
            r=p.add_run(s)
            r.font.size=Pt(10)
            r.bold=i==0
            r.font.name='Times New Roman'

with open('pairs.csv') as file:
    pairs=list(csv.DictReader(file))
with open('audit.csv') as file:
    results=list(csv.DictReader(file))
assert [x['field'] for x in results if x['assessment']=='candidate']==['07351-1212','05178+5402']
para('Two Candidate Wide Companions to Spectroscopic Binaries',True,15,True)
para('Julian  /  Working draft for independent review  /  16 December 2026',False,11,True)
para('Abstract',True,12)
para('Two Gaia DR4 spectroscopic binaries have faint neighbors with similar parallaxes and proper motions. The pairs are separated by 5.85 and 5.81 arcseconds. Both were resolved in earlier 2MASS observations. We find no prior pairing in the catalogs checked. Neither gravitational binding nor discovery priority is established.')
para('1. Selection and identification',True,12)
para('We searched within 32.4 arcseconds of 1,198 Gaia DR4 single-lined spectroscopic binaries for companions brighter than G = 18. We selected systems with primary parallax above 0.25 mas and proper motion above 2 mas per year. We required a proper motion difference below 1.3 mas per year and a parallax difference below four combined formal standard errors. We then screened astrometric quality, projected speeds and prior catalog entries. Of 157 matches, 44 passed the first quality and position cuts. Ten survived the nearby catalog checks. The 5 kpc and WDS Supplement searches excluded four more.')
para('Table 1. Gaia DR4 source identifiers. A denotes the unresolved binary.',True)
table([['Field','A','B']]+[[x['wds'],x['A'],x['B']] for x in (pairs[0],pairs[3])])
para('Field labels are coordinate references only. The Washington Double Star Catalog has not assigned discoverer codes to this work.',False,10)
para('2. Astrometry',True,12)
para('Table 2. Separation and position angle of B relative to A, east of north.',True)
table([['Field','Survey','Epoch','Separation','Angle']]+[[x['wds'],name,epoch,f'{float(sep):.3f}″',f'{float(pa):.2f}°'] for x in (pairs[0],pairs[3]) for name,epoch,sep,pa in [('2MASS',x['epoch2'],x['rho2'],x['theta2']),('Gaia DR4',x['epoch'],x['rho'],x['theta'])]])
para('The 2MASS positions provide an independent record of two sources. Precision is limited by image blending and positional uncertainty. The small differences between surveys do not establish orbital motion.')
doc.add_page_break()
para('3. Prior reports and physical interpretation',True,13)
para('We checked the Washington Double Star Catalog and Supplement, El-Badry et al. (2021), SUPERWIDE, the 5 kpc Gaia wide-binary catalog and Gaia DR4 pair tables. We compared both source identifiers and sky positions where available. Unindexed or pending reports may exist.')
para('Of six initial candidates, Gaia DR4 already gives resolved-pair solutions for fields 03359−4003 and 14322−6429. The multiplicity table also links the components of 17159−4619. That association alone does not imply a physical orbit. We set aside 18151−2950 because its nominal relative speed of 2.91 km/s exceeds the estimated projected escape speed of 0.88 km/s. Its radial velocity difference has an uncertainty of 1.39 km/s.')
para('07351−1212 in Puppis',True)
para('TYC 5405-1190-1 has a 2.5623-day spectroscopic orbit. Its neighbor lies about 3,820 au away in projection. The parallaxes differ by 0.69 combined standard errors. The measured relative tangential speed is 0.16 ± 0.16 km/s. Pan-STARRS DR2 records the faint source in 39 detections. Its 2MASS photometry carries contamination flags. Gaia flags the faint source velocity as invalid. Reliable spectroscopy is needed.')
para('05178+5402',True)
para('The binary has a 4.8233-day period. The projected separation is about 3,330 au. The parallaxes differ by 2.05 combined standard errors. The secondary has a catalog velocity of 24.16 km/s, close to the primary systemic velocity of 24.85 km/s. Gaia flags both extremes of its catalog range as invalid. Ten of 42 single-line epochs pass the validity flag and span 92.16 km/s. The span persists without the two deblended epochs. The single-star estimate cannot establish systemic agreement. Check for blending or another binary with independent spectra.')
para('4. Limitations and data credits',True,12)
para('We used inverse mean parallax for the distance scale and projected separation in the escape-speed estimate. Radial motion, true separation, mass uncertainty and survey systematics limit the binding test. No search-wide false-positive probability was estimated.')
para('This analysis uses ESA Gaia data processed by DPAC, the Washington Double Star Catalog maintained at USNO, 2MASS, Pan-STARRS and CDS VizieR. AI tools assisted with data analysis and drafting. Author verification and journal formatting remain pending.',False,10)
para('Sources',True)
para('ESA, Gaia DR4 archive, gaia_source, all_source_rvs, rvs_epoch_parameters_single and nss tables. Skrutskie et al. 2006, AJ 131, 1163. El-Badry et al. 2021, MNRAS 506, 2269. Hartman & Lépine 2020, ApJS 247, 66. Shariat et al., Gaia Wide Binaries (5 kpc), Zenodo 17957444. USNO, Washington Double Star Catalog and Supplement.',False,10)
doc.save('review_draft.docx')
