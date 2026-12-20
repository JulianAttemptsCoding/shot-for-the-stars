"""Draw the one-page Puppis review record from local nightly summaries."""
import csv
from pathlib import Path
from statistics import median,stdev
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

BASE = Path(__file__).resolve().parent
OUT = BASE.parents[1]/'output/pdf/puppis-review.pdf'
OUT.parent.mkdir(parents=True,exist_ok=True)
for label,name in [('body','calibri.ttf'),('bold','calibrib.ttf'),('serif','georgia.ttf')]:
    fm.registerFont(TTFont(label,str(Path("C:/Windows/Fonts")/name)))
ink,muted,teal,amber,line = '#132C42','#41586A','#006B69','#A04314','#CCDAE0'
p=Canvas(str(OUT),pagesize=(612,792),invariant=True)
p.setAuthor("Local research record")
p.setTitle("TYC 5405-1190-1 | A candidate wide companion in Puppis")
def text(x,y,s,size=11,font='body',color=ink,align='left',limit=540):
    length=fm.stringWidth(s,font,size)
    assert length<=limit,(s,length)
    p.setFont(font,size)
    p.setFillColor(HexColor(color))
    {'left':p.drawString,'right':p.drawRightString,'center':p.drawCentredString}[align](x,792-y,s)
def rule(x,y,x2,y2,color=line,width=.65):
    p.setStrokeColor(HexColor(color))
    p.setLineWidth(width)
    p.line(x,792-y,x2,792-y2)
def point(x,y,band):
    p.setFillColor(HexColor(teal if band=='y' else amber))
    if band=='y': p.circle(x,792-y,3.35,fill=1,stroke=0)
    else: p.rect(x-3.1,792-y-3.1,6.2,6.2,fill=1,stroke=0)
def para(y,words):
    for j,st in enumerate(words): text(40,y+14*j,st,11.3,limit=532)
def title(y,s):
    text(40,y,s,14,'bold')
def data(name):
    with (BASE/name).open() as f:
        return [{k:float(v) for k,v in r.items() if k in ('mjd','rho','pa')} for r in csv.DictReader(f)]
sets={'y':data('nights.csv'),'z':data('z_nights.csv')}
assert (len(sets['y']),len(sets['z']))==(6,3)
def year(r):return 2000+(r['mjd']-51544.5)/365.25

text(40,37,"PUPPIS     /     DOUBLE-STAR RESEARCH",10,'bold',teal)
text(572,37,"REVIEW COPY     •     18 DEC 2026",10,'bold',muted,'right')
rule(40,48,572,48,teal,1.5)
text(40,85,"A possible third star in Puppis",26,'serif')
text(40,109,"TYC 5405-1190-1    /    TIC 405169627    /    113.778132°, −12.209474°    /    J2017.5",11.3,'bold',muted)
para(134,["Two known sources lie 5.85 arcseconds apart. The brighter one is a 2.562-day spectroscopic binary.",
          "The faint star shares its apparent motion within the errors. A physical association remains unconfirmed."])
title(178,"What the images show")
for x,t in [(40,'Source'),(179,'Epoch'),(250,'Separation'),(355,'Angle'),(434,'Evidence')]:
    text(x,197,t,10,'bold',muted)
rule(40,202,572,202)
rows=[['2MASS','1998.21','5.78″','246.48°','Contamination flags']]
for k,d in sets.items():
    r,a=([t[c] for t in d] for c in ('rho','pa'))
    rows.append(['Pan-STARRS1  '+k,'%.2f'%median(map(year,d)),
        '%.2f ± %.2f″'%(median(r),stdev(r)),'%.1f ± %.1f°'%(median(a),stdev(a)),str(len(d))+' observing nights'])
rows.append(['Gaia DR4','2017.50','5.849″','246.05°','Catalog coordinates'])
for j,row in enumerate(rows):
    for x,st in zip((40,179,250,355,434),row):
        text(x,217+j*18,st,10.7,'bold' if j==3 else 'body')
rule(40,278,572,278)
text(40,293,"Angles run east of north. The ± values describe scatter across nightly medians. Epochs are medians.",10,'body',muted)
text(40,318,"Pan-STARRS1 nightly measurements",12,'bold')
point(342,314,'y')
text(351,318,'y band',10,'bold',teal)
point(402,314,'z')
text(411,318,'z band',10,'bold',amber)
rule(459,314,476,314,ink,1.3)
text(481,318,"Gaia reference",10,'bold')
for x0,key,lo,hi,gaia,ticks,label in [(40,'rho',5.64,6.04,5.849,[5.7,5.8,5.9,6.0],'Separation (arcseconds)'),
                                  (314,'pa',243.8,247,246.054,[244,245,246,247],'Position angle (degrees)')]:
    text(x0,339,label,10,'bold',muted)
    xx=lambda t:x0+34+(t-2010)*69
    yy=lambda v:347+81*(hi-v)/(hi-lo)
    for val in ticks:
        rule(xx(2010),yy(val),xx(2013),yy(val))
        text(x0+25,yy(val)+3,str(val),9,'body',muted,'right')
    rule(xx(2010),yy(gaia),xx(2013),yy(gaia),ink,1)
    for t in range(2010,2014):text(xx(t),442,str(t),9,'body',muted,'center')
    for k,d in sets.items():
        for r in d:point(xx(year(r)),yy(r[key]),k)
para(466,["The y analysis retained 12 of 17 exposures. For z, comparison stars and the bright primary determined",
          "which images qualified before measuring the faint source. It appeared in all five selected z exposures.",
          "None of the 115 comparison positions passed. Both filters share the telescope and Gaia starting positions.",
          "Saturation dominates the uncertainty. A bright check star showed typical offsets of 0.14″ in y and 0.24″ in z."])
title(549,"What evidence is still missing?")
para(568,["Gaia DR4 sources 3033874742246494848 and 3033874742246495744 differ in proper motion by",
          "0.052 ± 0.052 mas/yr. The projected separation is about 3,820 au. A co-moving field star remains possible.",
          "No match passed at 11 control positions. The 95% Wilson interval for that rate still reaches 26%.",
          "A resolved spectrum of the faint star and a better systemic velocity for the binary would test membership."])
title(648,"Credit and priority")
para(667,["The possible contribution is the proposed pairing. Searches of public double-star records may miss",
          "pending or older reports. Check priority and archival eligibility with the catalog team before submission.",
          "A discoverer designation requires external review. No code or name has been assigned to this proposal."])
rule(40,714,572,714)
text(40,731,"Sources and methods",10,'bold',muted)
links=[('Gaia','https://gea.esac.esa.int/archive/documentation/GDR4/'),
       ('PS1 / MAST','https://ps1images.stsci.edu/cgi-bin/ps1cutouts'),
       ('2MASS','https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/246/out'),
       ('WDS FAQ','https://www.astro.gsu.edu/wds/faq.html')]
for x,(label,url) in zip((161,211,296,360),links):
    text(x,731,label,10,'bold',teal)
    p.linkURL(url,(x,792-735,x+fm.stringWidth(label,'bold',10),792-721),relative=0)
text(40,750,"AI-assisted analysis for Julian   •   Local records in discovery/puppis and discovery/log, runs 20, 24 and 26.",9.6,'body',muted)
p.showPage()
p.save()
