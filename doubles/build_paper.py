"""Build the JDSO manuscript (Word .docx) from pairs.csv, following the JDSO Submissions template."""
import sys, numpy as np, pandas as pd
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.section import WD_SECTION
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
AUTHOR=sys.argv[1] if len(sys.argv)>1 else 'Julian [SURNAME]'
AFFIL=sys.argv[2] if len(sys.argv)>2 else 'Independent researcher, [City], [State]; [email]'
R=pd.read_csv('pairs.csv',dtype={'A':str,'B':str,'sb1':str})
doc=Document()
st=doc.styles['Normal']; st.font.name='Times New Roman'; st.font.size=Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'),'Times New Roman')
st.paragraph_format.space_after=Pt(4); st.paragraph_format.line_spacing=1.0
for s in doc.sections: s.left_margin=s.right_margin=Inches(0.75); s.top_margin=s.bottom_margin=Inches(0.8)
def cols(section,n):
    sp=section._sectPr; c=sp.find(qn('w:cols'))
    if c is None: c=OxmlElement('w:cols'); sp.append(c)
    c.set(qn('w:num'),str(n)); c.set(qn('w:space'),'360')
def para(text='',size=11,bold=False,italic=False,align=None,after=4):
    p=doc.add_paragraph(); p.paragraph_format.space_after=Pt(after)
    if align: p.alignment=align
    if text: r=p.add_run(text); r.font.size=Pt(size); r.bold=bold; r.italic=italic
    return p
import re
SUB=re.compile(r'(?<=[A-Za-zΔ])_(BP|RP|esc|t|G)')
def runs(p,t,f='',size=None):
    for k,seg in enumerate(SUB.split(t)):
        if not seg: continue
        r=p.add_run(seg); r.italic='i' in f; r.bold='b' in f
        if size: r.font.size=Pt(size)
        if k%2: r.font.subscript=True
def rich(parts,align=WD_ALIGN_PARAGRAPH.JUSTIFY):
    p=doc.add_paragraph(); p.alignment=align
    for t,f in parts:
        runs(p,t,f)
        r=p.runs[-1]
        if 's' in f: r.font.superscript=True
        if 'u' in f: r.font.subscript=True
    return p
def body(t): return rich([(t,'')])
def head(t): p=para(t,bold=True,after=3); p.paragraph_format.space_before=Pt(8); p.paragraph_format.keep_with_next=True
def table(title,header,rows,widths,foot=None,size=9):
    p=para(title,after=2); p.paragraph_format.keep_with_next=True
    t=doc.add_table(rows=1,cols=len(header)); t.style='Table Grid'
    for i,h in enumerate(header):
        c=t.rows[0].cells[i]; c.text=''; runs(c.paragraphs[0],h,'b',size)
    for row in rows:
        cells=t.add_row().cells
        for i,v in enumerate(row):
            cells[i].text=''; r=cells[i].paragraphs[0].add_run(str(v)); r.font.size=Pt(size)
    for row in t.rows:
        for i,w in enumerate(widths): row.cells[i].width=Inches(w)
        for c in row.cells: c.paragraphs[0].paragraph_format.space_after=Pt(0)
    if foot: q=para(foot,size=9,after=6)
    else: para(after=4)
# ---------------- title block (single column)
para('Six New Wide Companions to Gaia DR4 Spectroscopic Binaries',size=14,bold=True,align=WD_ALIGN_PARAGRAPH.CENTER)
para(AUTHOR,align=WD_ALIGN_PARAGRAPH.CENTER,after=0)
para(AFFIL,size=10,align=WD_ALIGN_PARAGRAPH.CENTER,after=8)
para('Abstract',bold=True,after=2)
n2=int(R.rho2.notna().sum())
body(f'We report six previously uncatalogued double stars in which one component is a single-lined spectroscopic binary with an orbit published in Gaia Data Release 4 (DR4). The pairs were found by searching within 33" of 1,198 photometrically variable Gaia DR4 spectroscopic binaries for companions with consistent parallax and proper motion, then removing every pair already listed in the Washington Double Star Catalog (WDS), its supplement, the El-Badry et al. (2021) and Hartman & Lépine (2020) wide-binary catalogs, and a 5 kpc Gaia wide-binary catalog. The new pairs have separations of 1.56" to 12.66" (projected 800 to 8,800 au) at distances of 510 to 1,360 pc. Parallaxes agree within 2.1 combined standard deviations, and tangential velocity differences are 0.16 to 1.39 km/s, below the estimated escape velocity in every case. Where both components have Gaia radial velocities (three pairs), they agree with the spectroscopic-binary systemic velocity within 2.1 standard deviations. Two Micron All Sky Survey (2MASS) images resolved {n2} of the pairs around 1998–2000 at the same position angle and separation. Fewer than 0.01 chance alignments are expected per pair. We conclude that all six are probable physical pairs, and that each is likely a hierarchical triple system with an inner spectroscopic binary of period 2.2 to 24 days. We present measures suitable for the WDS and ask that new discoverer designations be assigned.')
sec=doc.add_section(WD_SECTION.CONTINUOUS); cols(sec,2)
# ---------------- 1. Introduction
head('1. Introduction')
body('Many stars belong to systems of three or more components. Close binaries with periods of a few days are especially likely to have a distant tertiary companion (Tokovinin 2014). Such hierarchical triples help test how close binaries form, because a third star can shrink an inner orbit over time. Gaia DR4 publishes spectroscopic orbits for many single-lined binaries (SB1), while Gaia astrometry can identify faint companions several arcseconds away that share their distance and motion.')
body('Our objective was to find companions to Gaia DR4 spectroscopic binaries that have not been reported as double stars, measure them in the form used by the WDS (Mason et al. 2001), and test whether each pair is likely physical. Every pair in this paper is new to the WDS.')
# ---------------- 2. Equipment and Methods
head('2. Equipment and Methods')
body('This is an archival study; no telescope observations were made. Positions, parallaxes, proper motions, magnitudes and radial velocities come from the Gaia DR4 source table and spectroscopic orbits from the Gaia DR4 non-single-star orbit table (Gaia Collaboration 2026). Both were retrieved from the ESA Gaia archive. Positions from 2MASS (Skrutskie et al. 2006) provide a second, independent epoch.')
body('We started from 1,198 Gaia DR4 SB1 orbits with periods of 1.2 to 35 days, at least 12 radial-velocity epochs and a semi-amplitude above 18 km/s. All are variable in Gaia photometry, with skewed G-band light curves of the kind eclipses produce, but none is in the Gaia eclipsing-binary table. Around each, we listed every Gaia source within 33" brighter than G = 18. A companion was kept if its separation exceeded 0.9", its parallax agreed with the primary\'s within four combined standard deviations, and its proper motion differed by less than 1.3 mas/yr. Both stars also had to have a renormalized unit weight error (RUWE) below 1.6. The primary needed a parallax above 0.25 mas and a total proper motion above 2 mas/yr. We rejected pairs whose projected velocity difference would require more than five solar masses to bind them, and pairs within 110" of a WDS entry. This left 44 pairs.')
body('The surviving pairs were then compared with WDS, the WDS Supplement, the El-Badry et al. (2021) catalog of 1.3 million Gaia binaries, the SUPERWIDE catalog (Hartman & Lépine 2020) and the 5 kpc Gaia wide-binary catalog (Shariat 2025). We searched VizieR in cones of 60" to 120" and checked that the same queries returned entries in a control field. The six pairs reported here appear in none of them. The other 38 were already catalogued and were discarded.')
body('Position angle θ and separation ρ were computed from Gaia DR4 coordinates at the catalog epoch 2017.5. For the 2MASS epoch, we matched each component to the nearest 2MASS source after propagating its Gaia position to the 2MASS observation date, and required both matches to be within 1". We then computed θ and ρ from the 2MASS coordinates. Gaia positional errors are well below 1 mas at these magnitudes, so we quote θ to 0.1° and ρ to 0.01".')
body('To test whether each pair is physical we computed:')
for t in ['the parallax difference in combined standard deviations (Δϖ/σ);',
          'the tangential velocity difference Δv_t = 4.74 Δμ/ϖ, with ϖ the error-weighted mean parallax;',
          'the escape velocity at the projected separation, v_esc = (2GM/s)^½, using main-sequence masses estimated from absolute G magnitude (Pecaut & Mamajek 2013) plus 0.5 solar masses for the unseen spectroscopic companion;',
          'the difference between the companion\'s Gaia radial velocity and the SB1 systemic velocity, where available; and',
          'the expected number of chance companions. This is the number of field stars within 0.05° to 0.25° that share the primary\'s parallax (within three standard deviations) and proper motion (within the larger of 1 mas/yr and three times the pair\'s Δμ), plus one, scaled by the area within ρ.']:
    p=doc.add_paragraph(style='List Bullet'); runs(p,t); p.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY
# ---------------- 3. Data (tables in single column)
sec=doc.add_section(WD_SECTION.CONTINUOUS); cols(sec,1)
head('3. Data')
rows=[]
for r in R.itertuples():
    rows.append([r.wds,'NEW','AB',f'{r.G_A:.2f}',f'{r.G_B:.2f}',f'{r.theta:.1f}',f'{r.rho:.2f}',f'{r.epoch:.4f}','1','Gaia DR4 (G)'])
    if np.isfinite(r.rho2):
        rows.append(['','','',f'{r.J_A:.2f}',f'{r.J_B:.2f}',f'{r.theta2:.1f}',f'{r.rho2:.2f}',f'{r.epoch2:.4f}','1','2MASS (J)'])
table('Table 1. Measures of the new pairs. Discoverer codes are to be assigned by the WDS.',
      ['WDS','Disc.','Comp.','Mag A','Mag B','θ (°)','ρ (")','Date','N','Source'],rows,[0.85,0.5,0.45,0.55,0.55,0.55,0.55,0.75,0.3,1.1],
      foot='Positions for the WDS numbers are J2000. Dates are Julian years. Gaia magnitudes are G; 2MASS magnitudes are J. The 2MASS measure of 07351-1212 B carries contamination flags in all three bands.')
rows=[]
for r in R.itertuples():
    drv='—' if not np.isfinite(r.drv) else f'{r.drv:+.1f} ± {r.edrv:.1f}'
    rows.append([r.wds,f'{r.plx_A:.3f} ± {r.eplx_A:.3f}',f'{r.plx_B:.3f} ± {r.eplx_B:.3f}',f'{abs(r.dplx_sigma):.1f}',f'{r.dmu:.3f}',
                 f'{r.vt:.2f} ± {r.evt:.2f}',f'{r.vesc:.2f}',f'{r.s_au:,.0f}',drv,f'{r.p_chance:.4f}' if r.p_chance>=1e-4 else '<0.0001'])
table('Table 2. Physical tests. Parallaxes in mas, Δμ in mas/yr, velocities in km/s, projected separation s in au.',
      ['WDS','ϖ A','ϖ B','Δϖ/σ','Δμ','Δv_t','v_esc','s','ΔRV','Chance'],rows,[0.85,0.85,0.85,0.45,0.5,0.75,0.5,0.6,0.85,0.6],
      foot='ΔRV is the companion Gaia radial velocity minus the systemic velocity of the spectroscopic binary. Chance is the expected number of unrelated stars as close as the companion with the same parallax and proper motion. Uncertainties are formal Gaia errors.')
rows=[]
for r in R.itertuples():
    sbc='A' if r.sb1==r.A else 'B'
    rows.append([r.wds,r.coord_2000,r.A,r.B,sbc,f'{r.sb1_period_d:.3f}',f'{r.dist_pc:,.0f}'])
table('Table 3. Identifiers. Gaia DR4 source_id for components A (brighter in G) and B; which component is the SB1, its period in days, and the distance in pc from the mean parallax.',
      ['WDS','Precise J2000 position (A)','Gaia DR4 A','Gaia DR4 B','SB1','P (d)','d (pc)'],rows,[0.85,1.55,1.4,1.4,0.4,0.55,0.55])
doc.add_picture('cmd.png',width=Inches(6.2)); doc.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER
para('Figure 1: Gaia colour-absolute magnitude diagrams of the six pairs, using the mean parallax and no extinction correction. The dashed line is the Pecaut & Mamajek (2013) main sequence. Filled circles are component A and open circles component B',size=11,italic=True,align=WD_ALIGN_PARAGRAPH.CENTER,after=8)
sec=doc.add_section(WD_SECTION.CONTINUOUS); cols(sec,2)
# ---------------- 4. Discussion
head('4. Discussion')
notes={
'07351-1212':'TYC 5405-1190-1 is an early-type SB1 with P = 2.562 days. Its faint companion (Δm = 6.7 in G) lies close to the main sequence for an early M dwarf at the same distance. 2MASS resolved it in 1998 at θ = 246.5°, ρ = 5.78". The Gaia proper motions differ by only 0.05 mas/yr (0.16 km/s).',
'17159-4619':'Both components have Gaia radial velocities. The companion differs from the SB1 systemic velocity by −10.2 ± 6.8 km/s, within 1.5 standard deviations. Both stars are displaced from the unreddened main sequence in the direction expected from reddening by interstellar dust toward Ara. Both stars are affected similarly.',
'18151-2950':'Here component A, the brighter star, is a red giant (M_G ≈ 1.2, G_BP − G_RP = 1.40), and the spectroscopic binary (P = 24.2 days) is component B. The giant\'s radial velocity agrees with the SB1 systemic velocity within 2.9 ± 1.4 km/s. The projected separation of 8,800 au is the widest in the sample. This field toward the Galactic bulge is crowded, but only five field stars within 0.10° share the pair\'s parallax and motion.',
'05178+5402':'The radial velocities agree within −0.7 ± 3.7 km/s, the strongest kinematic match in the sample. The parallaxes differ by 2.1 combined standard deviations (1.756 and 1.723 mas). This is the only northern pair.',
'03359-4003':'This is the closest pair (ρ = 1.56") and has the largest magnitude difference (Δm = 4.9). It was not resolved by 2MASS. The companion has RUWE = 1.42, slightly elevated as is common for faint stars close to a bright neighbour. It is the most compact system, with a projected separation of 800 au.',
'14322-6429':'This pair at 2.03" was not resolved by 2MASS. Its tangential velocity difference of 1.39 ± 0.04 km/s is close to our estimated escape velocity of 1.49 km/s. Given the rough mass estimate and the unknown line-of-sight separation, we classify it as a probable rather than secure physical pair.'}
for r in R.itertuples():
    rich([(f'WDS {r.wds}. ','b'),(notes[r.wds],'')])
body('Across the sample, the expected number of chance alignments is below 0.01 per pair. A purely optical pair would also typically show a velocity difference of several km/s, while all six show velocity differences comparable to wide-binary orbital motion. For four pairs, 2MASS images taken about 18 years before Gaia recover the companion within 0.14" in separation and 0.7° in position angle. For WDS 18151-2950, the change in relative position (0.21") is about 2.4 times the formal 2MASS error, probably because of crowding in this bulge field, so we do not use that 2MASS measure as evidence. Because the primaries\' proper motions are small (3 to 22 mas/yr), this second epoch mainly confirms that each companion is a real source. Only for WDS 05178+5402 is the expected motion of a stationary background star (0.20") clearly larger than the observed change (0.05"). For the other pairs, the Gaia proper motions are the test of common motion.')
# ---------------- 5. Conclusions
head('5. Conclusions')
body('We have identified six previously unreported wide companions to Gaia DR4 single-lined spectroscopic binaries. Five pass every available test for physical association. One, WDS 14322-6429, is probable but less secure. Each system is probably a hierarchical triple with an inner orbit of 2.2 to 24 days and an outer projected separation of 800 to 8,800 au. We provide first measures for the WDS and request discoverer designations. The two closest pairs, at 1.56" and 2.03", should be followed up with high-resolution imaging. All systems would benefit from radial velocities of the companions to confirm that they are bound.')
head('Acknowledgements')
body('This research has made use of the Washington Double Star Catalog maintained at the U.S. Naval Observatory. This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement. This publication makes use of data products from the Two Micron All Sky Survey, which is a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center/California Institute of Technology, funded by the National Aeronautics and Space Administration and the National Science Foundation. This research has made use of the VizieR catalogue access tool, CDS, Strasbourg, France. The data queries and calculations were carried out with the help of an AI coding assistant (Claude, Anthropic). The author reviewed the methods and results, and the code and intermediate tables are publicly available (https://github.com/JulianAttemptsCoding/shot-for-the-stars/tree/main/doubles).')
head('References')
refs=['El-Badry, K., Rix, H.-W., & Heintz, T. M. (2021). A million binaries from Gaia eDR3: sample selection and validation of Gaia parallax uncertainties. Monthly Notices of the Royal Astronomical Society, 506(2), 2269–2295. https://doi.org/10.1093/mnras/stab323',
'Gaia Collaboration (2026). Gaia Data Release 4 documentation and archive. European Space Agency. https://gea.esac.esa.int/archive/documentation/GDR4/',
'Gaia Collaboration, Arenou, F., et al. (2023). Gaia Data Release 3: Stellar multiplicity, a teaser for the hidden treasure. Astronomy & Astrophysics, 674, A34. https://doi.org/10.1051/0004-6361/202243782',
'Hartman, Z. D., & Lépine, S. (2020). The SUPERWIDE Catalog: A Catalog of 99,203 Wide Binaries Found in Gaia and Supplemented by the SUPERBLINK High Proper Motion Catalog. The Astrophysical Journal Supplement Series, 247(2), 66. https://doi.org/10.3847/1538-4365/ab79a6',
'Mason, B. D., Wycoff, G. L., Hartkopf, W. I., Douglass, G. G., & Worley, C. E. (2001). The 2001 US Naval Observatory Double Star CD-ROM. I. The Washington Double Star Catalog. The Astronomical Journal, 122(6), 3466–3471. https://doi.org/10.1086/323920',
'Pecaut, M. J., & Mamajek, E. E. (2013). Intrinsic Colors, Temperatures, and Bolometric Corrections of Pre-main-sequence Stars. The Astrophysical Journal Supplement Series, 208(1), 9. https://doi.org/10.1088/0067-0049/208/1/9',
'Shariat, C. (2025). Gaia Wide Binaries (5 kpc) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.17957444',
'Skrutskie, M. F., et al. (2006). The Two Micron All Sky Survey (2MASS). The Astronomical Journal, 131(2), 1163–1183. https://doi.org/10.1086/498708',
'Tokovinin, A. (2014). From Binaries to Multiples. II. Hierarchical Multiplicity of F and G Dwarfs. The Astronomical Journal, 147(4), 87. https://doi.org/10.1088/0004-6256/147/4/87']
for t in refs:
    p=doc.add_paragraph(t); p.paragraph_format.left_indent=Inches(0.25); p.paragraph_format.first_line_indent=Inches(-0.25)
    for r in p.runs: r.font.size=Pt(10)
doc.save('JDSO_manuscript.docx'); print('saved')
